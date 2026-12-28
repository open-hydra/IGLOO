# Parallelization — MPI + OpenMP

IGLOO is parallel on **one axis only: particles**. MPI distributes parcels across ranks,
OpenMP distributes a rank's parcels across threads. The mesh and the gas field are
**read-only and fully replicated on every rank** — there is no domain decomposition, no
halo exchange, and no particle↔particle communication anywhere in the solve.

That is a deliberate design choice, and it is what makes the output **rank-count
invariant by construction** rather than by luck.

```mermaid
flowchart TB
    subgraph R0["rank 0 (root)"]
        S0["replicated setup:<br/>mesh · gas · BCs · pinning"] --> P0["own parcels<br/>ip ≡ 0 (mod N)"]
        P0 --> T0["OpenMP threads<br/>PARALLEL DO over parcels"]
    end
    subgraph R1["rank 1"]
        S1["identical replicated setup"] --> P1["own parcels<br/>ip ≡ 1 (mod N)"]
        P1 --> T1["OpenMP threads"]
    end
    subgraph RN["rank N-1"]
        SN["identical replicated setup"] --> PN["own parcels<br/>ip ≡ N-1 (mod N)"]
        PN --> TN["OpenMP threads"]
    end
    T0 --> A["rank-order sum<br/>source + euler accumulators"]
    T1 --> A
    TN --> A
    A --> W["root-only grid write<br/>(.tec)"]
    T0 --> M["per-rank .dat shards<br/>→ root merges → serial filenames"]
    T1 --> M
    TN --> M
```

## Why particles are safe to split

`integrate` is **write-only** with respect to the grid accumulators — `srcblock` and
`eulblock` appear only as arguments — so a parcel's trajectory never depends on another
parcel's deposition. The shared writes are `!$OMP ATOMIC` updates: **19** in
`src/lib/Lib_Integration.f90` — 11 grid accumulations (5 for the source field in
`computeSrcField`, 6 for the euler field in `computeEulField`), the 2 wall-impact sums of
`depositErosion` (with `[IGLOO-Erosion]`: the incident flow and the eroded flow of the cell and
material), 4 wedge-fold counters and the counters of injections without a cell and of stencil
refreshes — and 7 elsewhere, all diagnostic: the KH-RT warning count (`Lib_Breakup.f90`), the
block-change counters (`obj_particles.f90`) and the MPI failure flag (`IGLOO_Mod_MPI.f90`).

Consequence: any partition of the parcel set produces the same trajectories. Only the
*grid* accumulators and the wall sums need combining (`reduce_accumulators`), and summation is associative up to floating-point
re-association — which is why the grid `.tec` is compared with a tolerance while the
particle `.dat` files, written in parcel order ([Output model](#output-model)), are compared
byte for byte.

### The cross-rank sum is fixed in rank order

The ranks' partial accumulators are added in rank order, `((v0 + v1) + v2) + …`: rank r
receives the sum of ranks 0..r−1, adds its own part and passes it on, and the last rank's
total is broadcast (`mpi_ordered_sum_r8_array`). A library reduction (`MPI_Allreduce`) would
let the MPI library choose the association per message size and rank count — on Intel MPI
the ring algorithm (`I_MPI_ADJUST_ALLREDUCE=8`) and the default give different bytes on the
1672-parcel vortex cloud at three and four ranks. With the fixed order the grid fields at a
given rank count are the same bytes on every run, placement and library tuning, at one
thread per rank (inside a rank, the `!$OMP ATOMIC` deposits of several threads still land in
scheduling order). The cost per accumulator array is p − 1 point-to-point messages per 8 MiB
chunk plus one broadcast; the per-pass child counts and fold counters keep `MPI_Allreduce`
(integer sums are exact in any order).

## Level 1 — MPI, across ranks

### Ownership

One predicate, in `src/lib/IGLOO_Mod_MPI.f90`:

```fortran
owns_particle(ip) = (mod(ip - 1, mpi_size_) == mpi_rank_)
```

**Striped, not blocked**, and indexed **within a group**. Both choices are deliberate:
groups differ wildly in parcel count and per-parcel cost, and pinning sweeps faces
spatially, so striding decorrelates spatially-correlated cost. It is `pure`, so it can sit
in a loop condition without inhibiting optimisation.

!!! warning "Drive the loop bound from `gr%nInjected`, never `gr%nparticles`"
    `solve` overwrites `nparticles` with `nactive` once children exist. Using it would make
    ownership rank-dependent — and therefore make results depend on the rank count.

### Block mode

A parent that partitions the mesh by blocks gives IGLOO its map, `set_block_owner(owner)` before `setup_static`
(`owner(b)` = the rank of block b, the same array on every rank: `setup_static` compares it with rank 0's and stops
every rank on a difference). Each rank then integrates the parcels in its blocks; a parcel that enters another
rank's block is handed to that rank (`IGLOO_Mod_Handover`: one exchange of 64-bit packets, `IGLOO_Mod_Packet`, an
`MPI_Alltoall` of the counts and an `MPI_Alltoallv` of the words; a receiver takes them in source-rank, then send
order). Without a map, or at one rank, ownership is striped as above. Every rank still pins every block (the
pin-time draws run over all blocks in one stream), from the inflow-cell gas flow each block's owner broadcasts.

- **A time-accurate step** hands a parcel over at a stage (its stage state lies in another rank's block) and at the
  step's end (its end-of-step cell does).
- **A steady sweep** stops a parcel at the rank face it reaches, after its cell update and before any gas of the
  next block is read, and hands it over with the integration's state at the end of the sweep; the next sweep
  continues it on its new rank from that state. A parcel passes one rank face per sweep.

### The three choke points

The whole MPI surface is three places. Everything else is serial-identical code.

| # | Where | What it does |
|---|---|---|
| 1 | `owns_particle` in `solve`'s two `!$OMP PARALLEL DO` loops | each rank integrates only its stripe |
| 2 | `reduce_accumulators` at the end of `solve` | sum of the source and euler accumulators over the ranks, in rank order |
| 3 | `ps_close` in `solve`, `merge_rank_particle_files` in `writeout` | each rank's particle files are indexed by parcel block, the indices gathered on root, which merges the per-rank `.dat` shards into the one-rank files |

Every `#ifdef USE_MPI` in `src/` lives inside `IGLOO_Mod_MPI.f90`, apart from the timing
report's one gather in `IGLOO_Mod_Timing.f90` (a leaf module, so that any routine can mark a
phase); the rest of the tree calls their wrappers (`mpi_init_env`, `owns_particle`,
`reduce_accumulators`, …). A serial
build compiles the module to no-ops (`mpi_size_ = 1`, `mpi_is_root = .true.`,
`rank_suffix()` empty), so **the serial code path carries no MPI logic at all**.

### Rank-invariance is the hard part

Splitting the work is easy; getting *identical numbers* out of any rank count is not. Four
mechanisms carry it:

**1 — Per-parcel RNG streams.** Every parcel's stream is seeded from `(rng_seed, famID, ID)`,
so a stochastic draw (TAB child sizes, ETAB kick azimuths) depends only on the parcel, never
on which thread or rank happens to integrate it. A shared `random_number` stream inside the
parallel region would diverge with thread scheduling even on identically-seeded ranks.

**2 — Globally-banded parcel IDs.** Parcel IDs must be rank-*invariant*, not merely unique,
because `part%ID` seeds the scatter emission's marker phase (`mod(ID·φ, 1)`; a breakup child's from a 64-bit
hash of its ID, `childPhase`). A storage index would change with the partition and silently move the scatter cloud.

**3 — Child IDs by rule.** Parcels form generations: generation 0 is the n0 pinned parents (`1..nInjected`),
generation g + 1 the children of generation g. A child's ID is a function of its parent's ID and its ordinal o
(1..1000) alone: a parent P of generation g, P in (B(g), B(g+1)], gives its o-th child B(g+1) + (P − B(g) − 1)·1000 + o,
with B(0) = 0 and B(g+1) = B(g) + n0·1000^g (`childID`, `obj_condensed.f90`). Each generation owns its band, every
ID of the group is unique, and no rank needs another rank's counts: the breakup passes hold no collective, and each
rank's passes end when its own pass has no children. Four generations fit an int64 up to n0 = 9 214 148
(`childGenCap`): a parcel of the fourth generation sheds nothing (the stripped mass stays on it), and a family above
9 214 148 pinned parcels that sheds children is refused at set-up. The per-pass counts are summed over the ranks
once, after the passes, for the printout.

This holds because **every parcel is integrated by exactly one rank**: on pass 1 a non-owned parent is skipped and
must shed nothing (asserted after the pass); on passes ≥ 2 a rank holds only the children it created.

**4 — Burnout residues.** A combustion product's parcels are born during the solve on the rank that
integrated their parent, and that rank integrates them in the second pass (every burning material
before every product), without the ownership filter. A residue's ID is its group's offset plus its
parent's ID, both rank-invariant, so its RNG stream and its scatter emission do not depend on the
partition; the product's banner count is a sum over the ranks.

**5 — Block mode.** The time-accurate step gives the one-rank parcels bit for bit at a fixed step; the sums over
parcels (the books, the offer's per-cell rate sums, the stage source) are summed per rank and then in rank order:
they differ from one rank's by the order of a sum.

A steady sweep in block mode integrates a parcel's path one rank-to-rank piece per sweep: the parcel stops at the
rank face it reaches, and the next sweep continues it on the rank of the block it enters, from the state it
stopped in. K is the most rank faces one trajectory crosses; a parcel released in another rank's block counts one
more, and a breakup child or a burnout residue counts its parent's crossings before its birth. A steady block-mode
run prints it: root's hand-over line ends with `the most of one parcel <m>`, the largest hand-over count of any
parcel a steady sweep handed on any rank since set-up, over the whole run and not the last sweep (each parcel's count
travels with it, the time-0 hand-over included, and a child or a residue starts from its parent's at its birth); a
time-accurate run's line carries no such count. With m read from the line as it stands after the sweep being judged
(m = 0 while no parcel has been handed over: there is no line), "the sweeps since the last change of what a sweep
integrates are at least m + 1" is a safe test that that sweep equals the one-rank sweep: it can come late, never
early, except for a material that absorbs from an offer or loses mass to a removal, which meets the one-rank sweeps
at its converged state only. K also comes before the run from the
trajectories of a one-rank run and the owner map: along each trajectory, count the changes of the rank that owns the
block the path runs through (`tests/tools/steady_rank.py`, `handovers`, does it for the test boxes, rows written per
cell crossing).

Once what a sweep integrates holds (the gas, the births, the coupler's offers and removals, the switch of the
Eulerian moments), the particle files and the sources are the one-rank run's from the (K + 1)-th sweep after the last
change on. The parcels in transit survive each change (across a switch of the moments a parcel's state keeps its
physical slots and the moments start at zero, as at any cell entry); the moments enter the solver's error norm, so a
switch moves the steps as a change of the gas does. While the gas changes, each
piece is integrated on the gas of the sweep that runs it, from the state at the rank face where the previous
sweep's piece stopped; the dimensionless columns of its first row, and a breakup decision at its start, read the gas
sample that piece ended with. The part of a path beyond its j-th rank face therefore lags j sweeps, and its exit and
snapshot rows arrive j sweeps late: a sweep's exit file can hold two rows of one parcel or none, and a breakup child or
a burnout residue can appear twice, born from the parcel's new piece and from the arrival of its earlier one. The
merge writes both items of one key, rank 0's first, then in each rank's file order, and root prints, for each sweep
that writes its files, `[IGLOO] block mode: particle-file items sharing a parcel key: <n>`; once what a sweep
integrates holds, n is 0 from sweep K + 1. A
material that absorbs from an offer or loses mass to a removal takes each cell's share from the mass the parcels held
there in the sweep before, so its sweeps are an iteration of that held mass, which block mode runs with the lag: they
differ from the one-rank sweeps on a fixed gas too, and the two runs share only their converged state (a held mass
that reproduces itself gives every sweep the same pieces). A host must not compare with a one-rank run, nor take as converged, the sources
or particle files of the first K sweeps after the gas, the births, the offers, the removals or the switch of the
moments last changed: they hold pieces integrated in earlier sweeps and lack the parts still in transit.

!!! note "The `dNscat` pre-pass stays fully replicated"
    Do **not** add an ownership guard there. It computes the scatter quantum; striping it
    would give each rank a different quantum and desynchronise the cloud.

### Output model

Ranks write **shards**, root merges them:

```
trajectories-A-sweep1.rank2.dat        ← per-rank shard
        └── kind ── material ── sweep tag ── rank marker
```

`rank_suffix()` composes **after** the sweep tag, so `<kind>-<material><sweeptag>` stays the
logical file identity and `.rank<r>` is a pure shard marker: the merge of a sweep reads
`<logical>.rank0.dat` … `<logical>.rank<N-1>.dat`.

Every shard is written in parcel order ([Particle-file output path](#particle-file-output-path))
and **indexed**: each parcel's block and each line every shard holds (the `variables=` line, a
zone line) is one entry (group, key, offset, length), the key of a block being its parcel's ID
and a shared line carrying group 0 or key 0. When a material's files close, each rank checks
that its index covers every byte of its shard, and the indices are gathered on root.
`writeout` then merges each file on root by a **k-way merge on (group, ID)**: every shard is
read once, in its own order, and each block is copied as it is, no record parsed. The material
and group loops are fully replicated (only the parcels inside them are striped), so every
shard holds the same shared lines: root writes each once and checks its bytes against every
shard. The merged file is the one-rank file byte for byte. Structural disagreement is
**fatal**, never patched over: a shared line that differs between shards, one parcel's block
in two shards (a steady sweep in block mode writes both items of one key: above), or an index that does not tile its
shard or leaves (group, ID) order aborts
the run, because merging anyway would produce a file that loads in Tecplot and is wrong.

At one rank the suffix is empty and nothing is indexed or merged, so **a serial run keeps
byte-identical filenames**. Root deletes the shards after the merge; nothing downstream needs
to know the rank count.

Grid output (`.tec`) is **root-only**, after the cross-rank sum.

## Level 2 — OpenMP, within a rank

Two `!$OMP PARALLEL DO SCHEDULE(DYNAMIC)` loops in
`src/lib/obj_IGLOO.f90::solve` — one for the breakup path, one for the
no-breakup path. `DYNAMIC` because per-parcel cost varies by orders of magnitude (a parcel
that breaks up 200 times against one that exits immediately).

Ownership composes with threading trivially: the stripe filter is a `cycle` at the top of the
loop body, so MPI and OpenMP are genuinely orthogonal axes.

`setupRHS` writes module-level per-material state, so **materials must be set up and
integrated sequentially** — the parallelism is over particles *within* a group. There is a
runtime tripwire: `error stop` if `setupRHS` is ever called inside a parallel region.

### Fatal errors inside the parcel loop

MPI is initialised at `MPI_THREAD_FUNNELED`: every MPI call is made by the master thread
outside the parallel regions, so a worker thread may neither call `MPI_Abort` nor stop its rank
while the others wait in the next collective. Under MPI the fatal sites reachable inside the
parcel loop — a non-finite step size after the update (`integrate`), an unknown BC code at
injection (`initializePart`), a wedge fold that leaves the sector (`axisymFold`) — record the
first message (`region_fail`) and drop their parcel; `integrate` returns at entry once a failure
is recorded and ends the parcels in flight at their next segment; when the loop has joined, the
master thread calls `region_fail_check`, which prints `[IGLOO rank r] ABORT: <message>` and
aborts every rank. A serial run stops at the site as before, with the same message and exit
code. A particle file's writer handed a block outside its window, or two blocks for one parcel
(`ps_put`), takes the `region_fail` path in every build. Two guards stay `error stop` under MPI: the gas `cp <= 0` check of the evaporation models
(a `pure` procedure) and the parameter checks of the breakup size samplers (inside a rejection
loop); Intel MPI's launcher then ends the whole job on the rank's non-zero exit.

## Embedding contract

For a parent solver driving IGLOO:

- **The parent owns `MPI_Init` / `MPI_Finalize`.** The library never finalizes MPI.
- **`external_gas` must be passed identically on every rank** — replication is assumed, not
  checked.
- The hook is `setup_static(external_gas)` **once**, then
  `reset_state(gas)` → `solve` → `writeout` **per sweep**. `solve` hard-errors via
  `stateIsFresh` if `reset_state` did not run.
- **Block mode at gas order 2:** a `reset_state(gas)` zeroes the gas of the blocks other ranks own, and with it the
  partner layers. The parent hands both layers of every face in `rank_faces` (`set_partner_face`) after every
  `reset_state(gas)`. Otherwise the partner check stops the run (`... was never handed (set_partner_face)`).
- **Block mode, life cycle:** the parent calls `MPI_Init_thread` (`MPI_THREAD_FUNNELED`), then `mpi_init_env()` on
  every rank before `mpi_bcast_orion`, and finalises MPI itself. IGLOO communicates on `MPI_COMM_WORLD` from the
  master thread outside its parallel regions; its only point-to-point messages are the rank-ordered sum's, tag 7101.
- **Block mode, gas:** the mesh carrier is the same on every rank; the gas of block b is read on its owner only (the
  carrier holds every block with its full bounds, the values of the blocks other ranks own are free: IGLOO zeroes
  them), and so are the gas mass flow and velocity of the owned blocks' inflow cells (`cell%mdotGas`,
  `cell%uGasFace`).
- **Block mode, collective entry points** (every rank calls them, in the same order): `setup_static`, `solve`,
  `writeout`, `next_step`, `Shared_Step_Begin` (every rank must give the same step), `Shared_Step_Stage`,
  `Shared_Step_Events`, `Shared_Step_End`, `relaxation_time`, `parcel_totals`, `write_population`,
  `read_population`. `next_step`, `relaxation_time` and `parcel_totals` return the value over every rank, the same
  on every rank; `next_step` and `relaxation_time` stop inside a step. Local: `set_partner_face`, `rank_faces`,
  `exchange_rate`, `gas_rate`, `add_birth_rate`, `birth_pass`, `add_absorption_rate`, `add_removal_rate`,
  `set_output`, `set_time`, `run_time`, `take_removed`, `injected_totals` (the same on every rank).
  `add_absorption_rate` and `add_removal_rate`, as `add_birth_rate`, refuse a block another rank owns (`block b
  belongs to rank r`): only the owner's parcels read it. `solve` and `Shared_Step_Begin` agree over the ranks that
  some rank posted one, so every rank sums the absorbed, removed and held mass. `clear_import_rates` goes on every
  rank: that agreement would raise again a flag cleared on one rank alone. `track_processed` goes on every rank: it
  adds rows to the source arrays, which the ranks sum together.

Recommended placement: one rank per NUMA domain, its threads on that domain's cores with
`OMP_PLACES=cores` and `OMP_PROC_BIND=close` ([Measured performance](#measured-performance)). With Intel
MPI: `I_MPI_PIN_DOMAIN=omp` and `OMP_NUM_THREADS` = the cores of one domain (under SLURM a `numactl` around
`mpirun` does not pin the ranks); with Open MPI: `mpirun --map-by numa --bind-to numa`. With either,
`KMP_STACKSIZE=100M` and `ulimit -s unlimited`.

## Particle-file output path

Every particle file (trajectories, exit records, scatter cloud, snapshot, plane crossings) is
written the same way. While a parcel is integrated, its rows are held as numbers, one list per
file; when it ends, its thread formats them with IGLOO's own formatter of the files' edit
descriptors (`IGLOO_fmt`: no Fortran runtime lock, no formatted I/O in the parcel loop) and
hands one byte block per file to that file's writer, under the file's critical section. The
writer writes the blocks of a parcel loop in **parcel order**: a block is written when its
parcel is the next one, followed by the blocks after it that are ready; a block that arrives
early waits. Before the loop the master marks the parcels that leave no block (not owned under
MPI, filtered by `probe-ids`); after it, it checks that every parcel's block was written and
that nothing is held. Every particle file is thus in (group, parcel ID) order at every thread
count.

The waiting blocks are held in memory within a budget over all the files, 64 MiB by default;
`IGLOO_IOBUF_BYTES` in the environment sets it in bytes (a negative value, or one that does not
read as an integer, stops the run). A block that would exceed it goes to the file's spill file, a Fortran scratch file
deleted when the particle file closes, and is copied into the file at its turn. Memory is
therefore, per thread, one parcel's rows and their formatted block, plus the budget, whatever
the size of the cloud. The `particle files` line of the [timing report](#per-phase-timers)
gives the budget, the most bytes held, the bytes spilled and the largest block.

The writer takes its critical section once per parcel and file, not once per record: on
`khrt-stress` the largest stream, the scatter cloud, holds 38 017 markers from 726 parcels
(5.5 MB, 7.5 kB per parcel).

## Per-phase timers

`[IGLOO-IO] timers = on` makes `writeout` print an `[IGLOO-timing]` report of the sweep it
closes (under hydra-MI2, which calls `writeout` once, of every solve since setup). Off by default,
and then nothing is printed.

| line | content |
|---|---|
| `sweep` | sweep number, solves covered, ranks, threads of rank 0 |
| `phase` | wall time of rank 0, with the minimum and maximum over the ranks |
| `thread` | parcels integrated and the time spent inside `integrate`, per thread of rank 0 |
| `rank` | parcel-loop wall time, parcels, threads, summed `integrate` time and the thread max/mean, per rank |
| `imbalance` | max/mean over the ranks of the parcel-loop wall time |
| `sizes` | allocated real values per rank: gas fields, geometry arrays, accumulators at the solve shape |
| `particle files` | the particle files' ordered window: its memory budget, the most bytes it held (the maximum over the ranks), the bytes it moved to its spill file (summed over the ranks) and the largest parcel block |
| `cycles` | the counters' state; with counters on every thread, each phase's user-mode core cycles summed over threads and ranks (with the minimum and maximum over the ranks), and the sweep and setup totals with the sweep's aggregate GHz |

Phases, in order: `setup:input` (input files), `setup:gas-read` (the gas field: the Tecplot read,
or the copy of the field a parent hands in), `setup:blocks` (block allocation, geometry, dual
weights and metrics, block-interface links), `setup:gas-import`, `setup:pinning`; then per
sweep `accumulators` (allocation and zeroing), `ghost-fill` (gas-order 2), `parcel-loop`,
`census` (after each breakup pass, this rank's children counted and built; no cross-rank step), `reduce` (cross-rank sum of the
accumulators), `finalize`, `smoothing` (the mollifier across the blocks, timed apart from the
finalize around it), `writeout+merge`, and
`solve-other` (the rest of `solve`: file opens, the scatter pre-pass, ODE set-up). Setup
phases are repeated in every report; sweep phases restart at zero after each.

The report costs one `MPI_Gather` of a fixed per-rank record after the files are written, outside
every loop; no other collective is added. The per-parcel accounting reads the clock twice per
parcel and only when `timers = on`.

The cycles come from one `perf_event_open` counter per OpenMP thread (`src/lib/igloo_cycles.c`),
opened by each thread of the team when timing is first known to be on and read by the master at
every phase switch. Perfect parallelism keeps the total cycles of a phase constant whatever the
clock, so `C(1)/C(N)` is a parallel efficiency with the chip's frequency scaling divided out. The
counters count user mode only: the kernel time of reading and writing files is not counted, so the
cycles of the input and output phases are not their cost. Idle threads spin for a while after a
parallel region (Intel's OpenMP for `KMP_BLOCKTIME`, 200 ms by default) and that spin lands in the
cycles of the phase that follows: the parcel loop's and the sweep's cycles are comparable from run
to run, the cycles of a short serial phase after a parallel region are not unless the wait policy
(`KMP_BLOCKTIME`, `OMP_WAIT_POLICY`, `GOMP_SPINCOUNT`) is stated with them. `setup:input` carries
no cycles (`-`): it starts before the input that turns timing on is read.

The state line is one of `counters N of M thread(s) on R rank(s)` (every thread counts),
`unavailable: not built` (no C compiler, `IGLOO_CYCLES=OFF`, or a parent project such as
hydra-MI2), `unavailable: perf_event_open failed on every thread` (a kernel that refuses unprivileged
counters, `perf_event_paranoid` above 2, or a container), or `incomplete` (some threads only); the
last two name the slots without a counter and the class of their error (refused `EACCES`/`EPERM`,
over a limit `EMFILE`/`ENFILE`/`ENOMEM`, another error), and none of the three prints cycle figures.

## Measured performance

One exclusive node per job: four Intel Xeon Gold 6230 sockets of 20 cores, one NUMA domain each, one
hardware thread per core used; the hybrid build (ifx 2023.0, Intel MPI 2021.8, `-xHost`, TecIO off, the
cycle counter on). Every number is the median of five repetitions (the box: three), and every efficiency
is taken against the 1 × 1 point of the same workload in the same job, on the same node:

- `E` = (T(1)/N) / T(N) for N slots (ranks × threads), on the ranks' lifetime (*life*: the first rank's
  start to the last rank's end, the launcher's start-up excluded) and on the *sweep* (the nine sweep
  phases of the timing report, the set-up excluded);
- `C` = C(1)/C(N) on the user-mode core cycles of the sweep and of the parcel loop: perfect parallelism
  keeps them constant whatever the clock, so `C` holds the parallel losses without the fall of the clock.

The 192 measured points, each with the job, node, commit and binary it came from, are in
`results/measured-performance.tsv` of igloo-bench, the timing harness kept in its own repository (written by
its `analysis/results.py`); every number below is a cell of that table or computed from the cells of one
job. The curves of `box-4fam` and `vie-plait-dense` ran ORION's reader of the gas file and ORION's writer of
the grid output (what `IGLOO_TEC_FAST=0` selects), the curve of `khrt-stress` IGLOO's own;
[The gas read and the grid write](#the-gas-read-and-the-grid-write) measures the box with IGLOO's own.

| workload | what it loads | life at 1 × 1 |
|---|---|---|
| `khrt-stress` | KH-RT breakup, 726 parcels with the children, their particle files (a scatter cloud of 38 017 markers) | 6.3 s |
| `vie-plait-dense` | 250 parcels at gas order 2 | 9.4 s, 2.0 s of it set-up |
| `box-4fam` | 300 × 100 × 100 cells, four families, 40 000 parcels at gas order 2, source and Eulerian output, no particle output | 2269 s |

From 4 to 32 slots each split spreads its cores evenly over the four sockets (one rank of four threads:
one core per socket; four ranks: one per socket); the 80-slot splits use Intel MPI's `omp` domains, each
rank on `OMP_NUM_THREADS` consecutive cores, so that 4 × 20 is one rank per socket. The threads are bound
with `OMP_PROC_BIND=close` and `OMP_PLACES=cores`. The fastest split at each slot count:

| workload | slots | split | life | E life | E sweep | C sweep | C loop |
|---|---|---|---|---|---|---|---|
| `box-4fam` | 4 | 4 × 1 | 806.8 s | 0.703 | 0.836 | 0.952 | 0.995 |
| | 8 | 4 × 2 | 559.2 s | 0.507 | 0.692 | 0.944 | 0.986 |
| | 16 | 4 × 4 | 432.9 s | 0.328 | 0.522 | 0.948 | 0.983 |
| | 32 | 4 × 8 | 367.8 s | 0.193 | 0.352 | 0.934 | 0.982 |
| | 80 | 4 × 20 | 331.4 s | 0.086 | 0.175 | 0.904 | 0.983 |
| `khrt-stress` | 4 | 1 × 4 | 2.10 s | 0.750 | 0.974 | 0.975 | 0.986 |
| | 8 | 1 × 8 | 1.40 s | 0.560 | 0.936 | 0.947 | 0.974 |
| | 16 | 1 × 16 | 1.07 s | 0.367 | 0.847 | 0.900 | 0.949 |
| | 32 | 1 × 32 | 0.91 s | 0.216 | 0.738 | 0.816 | 0.906 |
| | 80 | 1 × 80 | 0.92 s | 0.086 | 0.423 | 0.604 | 0.736 |
| `vie-plait-dense` | 4 | 1 × 4 | 4.44 s | 0.527 | 0.873 | 0.893 | 0.978 |
| | 8 | 1 × 8 | 3.62 s | 0.323 | 0.751 | 0.796 | 0.967 |
| | 16 | 1 × 16 | 3.28 s | 0.179 | 0.538 | 0.632 | 0.891 |
| | 32 | 1 × 32 | 3.26 s | 0.090 | 0.285 | 0.473 | 0.847 |
| | 80 | 8 × 10 | 3.28 s | 0.036 | 0.140 | 0.488 | 0.727 |

Three things separate the efficiency in seconds from the efficiency in cycles:

- **The clock.** A socket's clock falls as more of its cores are busy. The box's parcel loop, where every
  thread is busy in user mode, runs at 3.78 GHz per core on one core and at 2.46 GHz with all eighty busy
  (its cycles per core-second); at 4 × 20 its time efficiency, 0.640, is its cycle efficiency, 0.983,
  times the ratio of the two clocks.
- **The serial parts.** On the box, rank 0 reads the gas file (`setup:gas-read`, 177.9 s at 4 × 20) and
  writes the source and Eulerian grid fields (`writeout+merge`, 105.5 s) at every split: 283 s of the
  331 s at 4 × 20, while the parcel loop takes 1973 s on one core and 38.5 s at 4 × 20 (IGLOO's reader
  and writer: 2.84 and 6.95 s at 4 × 20, [below](#the-gas-read-and-the-grid-write)). The rest of the sweep
  outside the loop is a few seconds (at 4 × 20: smoothing 2.2 s, finalize 1.3 s, reduction 0.8 s).
- **Waiting.** On `vie-plait-dense` the 250 parcels run out: from 16 threads the last parcels keep a few
  threads busy while the others wait (thread busy max/mean 1.100 at 1 × 16, 1.084 at 1 × 32), and the
  2.0 s set-up is most of the lifetime (3.28 s at 16 slots, 3.26 s at 32, 3.28 s at 80). On `khrt-stress`
  the particle output does not hold the threads: at 1 × 32 the loop keeps `C` = 0.906 with the scatter
  cloud on, 0.910 with it off and 0.903 with it off and the Eulerian output (more deposits) on, each
  against its own one-core point (thread busy max/mean 1.048); its sweep is 0.24 s of a 0.91 s lifetime
  at 32 slots.

The 80-slot splits, median life (sweep) in seconds; one column with `OUTPUT/` on tmpfs:

| split | `box-4fam` | `khrt-stress` | `khrt-stress`, tmpfs | `vie-plait-dense` |
|---|---|---|---|---|
| 1 × 80 | 333.0 (152.9) | **0.92** (0.17) | 0.90 (0.15) | 3.79 (1.26) |
| 4 × 20 | **331.4** (149.0) | 1.59 (0.20) | 1.53 (0.15) | 3.82 (0.58) |
| 8 × 10 | 340.8 (154.1) | 0.96 (0.22) | — | **3.28** (0.61) |
| 16 × 5 | 356.7 (162.4) | 1.05 (0.25) | — | 3.44 (0.64) |
| 20 × 4 | 367.1 (170.1) | 1.13 (0.29) | — | 3.53 (0.67) |
| 40 × 2 | 405.9 (189.0) | 1.65 (0.44) | — | 4.16 (0.79) |
| 80 × 1 | — | 3.43 (0.79) | 3.25 (0.61) | 6.78 (1.20) |

The box at 80 × 1 is not run: eighty ranks at the finalize peak would exceed the node's memory (each rank
allocates 1474 MiB; 2.6 GiB resident per rank at 4 × 20). Every rank beyond one per socket repeats work:
from 4 × 20 to 40 × 2 the gas read grows from 177.9 to 209.6 s (the other ranks busy-wait for it, and the
reading core's clock falls with every busy core), the grid write from 105.5 to 120.9 s, the smoothing,
which every rank runs on the whole field, from 2.2 to 18.8 s, and the reduction from 0.8 to 3.7 s. On
`khrt-stress` at 4 × 20, with `OUTPUT/` on tmpfs, opening the output files (`solve-other`) takes 0.001 s
instead of 0.015 s.

**Placement.** Inside one rank, placing the threads trades the clock against the cycles: the box's 1 × 20
runs its loop at 2.53 GHz per core on one socket (`C` 0.983) and at 3.43 GHz spread over four (`C`
0.878), and the spread sweep is 10 % shorter. One rank per socket has both: at 4 × 20 the box's loop keeps the cycle efficiency of one socket, 0.983, on
all eighty cores, against 0.808 for 1 × 80. Interleaving the pages of one rank over the four NUMA domains
(`numactl --interleave=all`) moves the sweep by −0.4 % to +5.0 % at 1 × 40 and 1 × 80, and the loop's
cycle efficiency by at most 0.014: the loss of a rank spread over the sockets does not come from where its
pages are.

**Noise.** A second copy of the binary in its own directory (the A/A twin) reproduces the medians within
0.2 % in life and in sweep (the box at 4 × 20, the other two at 1 × 1 and 4 × 20), except `khrt-stress`
at 4 × 20, whose sweep lasts 0.20 s: 0.4 % in life and 2.6 % in sweep (5 ms). Over the repetitions the
standard deviation of the lifetime is 0.2–0.7 % at 1 × 1 and on the box's 4 × 20, except `khrt-stress` at
1 × 1: 1.7 %, from its first repetition, 3.8 % above the median (the twin's 0.2 %).

**Choosing the split.**

- **A large mesh**: one rank per NUMA domain, its threads on that domain's cores. On this node that is
  4 × T, the box's fastest split at every slot count: at 4 slots 4 × 1 takes 8 % less sweep than 1 × 4;
  at 80, 4 × 20 takes 2.6 % less sweep than 1 × 80 (its loop 38.5 s against 44.5 s).
- **Particle output**: one rank and its threads, the fastest split of `khrt-stress` at every slot count
  (1.07 s at 1 × 16, 0.91 s at 1 × 32 and 0.92 s at 1 × 80, of which the sweep takes 0.42, 0.24 and
  0.17 s).
- **More ranks than NUMA domains** add only the replicated work (the box: 331 s at 4 × 20, 357 s at
  16 × 5, 406 s at 40 × 2), and interleaving the pages does not replace one rank per domain.

### The gas read and the grid write

The box with IGLOO's reader and writer: rank 0 converts the gas file's values on its OpenMP threads; for the
grid output it formats the mesh and the fields from the solver's own arrays on its OpenMP threads and writes
them in large blocks, and with several ranks the phase ends with the merge of the ranks' particle files (here
the exit records) into one file. One job on one node, three repetitions per point; before each repetition the
job drops the gas file from the node's page cache, so every run reads it from the file server. Medians, the
range of the grid write over the repetitions in brackets, beside the curves above (ORION's reader and writer,
medians), in seconds:

| split | `OUTPUT/` | particle-file merge | life (sweep) | `setup:gas-read` | `writeout+merge` | ORION's: life, `setup:gas-read`, `writeout+merge` |
|---|---|---|---|---|---|---|
| 1 × 1 | `/data_fast` | none | 2025.2 (2005.0) | 16.60 | 31.53 [31.49–31.72] | 2268.8, 177.3, 105.9 |
| 1 × 80 | `/data_fast` | none | 59.9 (53.7) | 2.11 | 5.75 [5.67–5.82] | 333.0, 176.8, 105.8 |
| 4 × 20 | `/data_fast` | 4 ranks | **60.5** (53.2) | 2.84 | 6.95 [6.88–7.02] | 331.4, 178.1, 106.0 |
| 4 × 20, the twin | `/data_fast` | 4 ranks | 58.7 (51.3) | 2.89 | 7.05 [6.84–7.12] | 331.6, 178.1, 105.9 |
| 40 × 2 | `/data_fast` | 40 ranks | 114.5 (95.8) | 12.58 | 20.93 [20.62–21.05] | 405.9, 210.5, 121.9 |
| 4 × 20 | `/dev/shm` | 4 ranks | 57.5 (50.1) | 2.84 | 3.82 [3.80–3.83] |  |

With `OUTPUT/` on `/dev/shm` the phase holds the code's part alone (the formatting, the merge and a write
into memory) and repeats within 0.04 s. On `/data_fast`, a file system other jobs share, the same phase at
4 × 20 ranges over 6.84–7.12 s in the six runs of the point and its twin: the file system's part varies with
its load, and the table gives it with its range. The twin, a second copy of the binary in the same job, has a
median life 3.0 % shorter (sweep 3.5 %), its grid write 0.10 s longer. At 4 × 20 the parcel loop takes 39.4 s
of the 60.5 s. The box's six output files at 4 × 1 (one thread per rank and the cross-rank sum in rank order
make them byte-reproducible) are identical to those of a build with ORION's reader and writer.

## How this is verified

Rank-count invariance is **gated**, not assumed. Thirty-three MPI cases run under `mpiexec`
(`tests/mpi/`, and `mpi-khrt-deep` on `tests/breakup/khrt-deep/`), registered only in a `USE_MPI` build:

| gate | ranks × threads |
|---|---|
| `mpi-drag-stokes` | 2 × 2 |
| `mpi-conv-nu` | 4 × 2 |
| `mpi-khrt` | 4 × 2 |
| `mpi-khrt-plane` | 4 × 2 (the planes file, children born on their parent's rank) |
| `mpi-khrt-deep` | 4 × 1 (children to the fourth generation, against one rank) |
| `mpi-bc-center-2grp` | 4 × 2 |
| `mpi-two-mat` | 4 × 2 |
| `mpi-timing-report` | 4 × 2 (the per-rank lines of the timing report) |
| `mpi-psd-table` | 4 × 2 (a tabulated injection law) |
| `mpi-two-fam-bc-2blk-ord2-dual-np3` | 3 × 2 (gas-order 2 across a 101 face, against one rank) |
| `mpi-consistency` | 1 vs 4 ranks, then 4 ranks at 1 and 5 threads: `.dat` bytes, layout, `.tec` |
| `mpi-consistency-two-mat` | the same, two materials |
| `mpi-consistency-psd` | the same, 20 000 parcels whose sizes every rank draws from a tabulated law |
| `mpi-consistency-residue` | the same, combustion residues on their parent's rank |
| `mpi-consistency-chimera` | the same, two overlapping blocks joined by chimera faces, the field mollifier on |
| `mpi-consistency-chimera-shift` | the same, block 2 shifted by half a cell |
| `mpi-determinism` | 3 and 4 × 1: grid bytes independent of the collective algorithm, within 1e-12 of n = 1 |
| `mpi-particle-binary` | 1 and 4 × 2: the binary particle files byte for byte, no shard left |
| `mpi-ta-refuse-ranks` | 2 × 1: a time-accurate run refused at set-up, after the rank witness |
| `mpi-repeat-<case>` (14) | 2 × 2: every two-sweep repeatability case but `burn-box-residue` (the embedding mode) |

Each case symlinks its parent case's `INPUT/`, `input.ini` and `check.py`, so the fixture and
the oracle are shared with the serial gate — the MPI case adds only the launch and the
witness.

Block mode has cases of its own, at 2 to 4 ranks: `mpi-block-*`, `mpi-handover`, `mpi-partner-*` (the owner map and its refusals, the packets, the hand-over, the
partner layers at gas order 2); `mpi-ta-rank-*` (the time-accurate step: the parcels, the books, the offer, the
injection, the exit records and snapshots against the one-rank files); `mpi-steady-rank-*` (steady sweeps: from
sweep K + 1 on every particle file and the source field the one-rank sweep's, the binary particle files byte for
byte on seven decks (wrap, database, 101 with rows by distance and with the moments switched, KH-RT, evaporation,
wedge, residue), each sweep up to K by the hand-over rule; the two limits of the record word). They ran with GNU
Fortran 12.2.1 and Open MPI 4.1.4, TecIO off; not with the Intel compilers or Intel MPI.

!!! warning "The rank witness is load-bearing"
    Every MPI case greps the solver log for `MPI ranks = <n>`. **Without it a serial binary
    launched under `mpiexec -n 4` passes every oracle while decomposing nothing** — four
    independent full sweeps clobbering each other's output still satisfy a per-particle
    trajectory check.

Measured invariance: every merged `.dat` byte-identical to the one-rank file at n = 2, 3, 4, 5, 7
(`coupled-body` and `khrt-e2e`, one thread per rank); grid `.tec` bit-identical at n = 1, 2, 4 on
most cases (worst 1.8e-23 of field scale on `vie-plait`, from `!$OMP ATOMIC` re-association).
Shard count scales as 3n while the merged record total stays invariant — **that is what proves
partitioning rather than replication**. Balance at n = 7: 33–47 exit records per rank. The gates
are falsifiable: a child ID that depends on the rank (the ordinal plus the rank number) turns `mpi-khrt` red at
4 ranks (176 of the 231 children its check reads, those of parents other than 1, off the rule).

## Build

```bash
# hybrid MPI + OpenMP
./install.sh build --compilers=intel --use-openmp --use-mpi
mpirun -n 4 ./bin/IGLOO
```

For output-heavy runs put `OUTPUT/` on tmpfs (`mkdir -p /dev/shm/$USER/<case> && ln -s
/dev/shm/$USER/<case> OUTPUT`): on `khrt-stress` at 4 × 20 it shortens the sweep from 0.20 to 0.15 s and
the opening of the output files from 0.015 to 0.001 s ([Measured performance](#measured-performance)).

With `--use-tecio` an MPI build links ORION's `teciompi` (built once into
`lib/ORION/lib/TecIO/teciompi-install-*`). ASCII `.tec` I/O needs no TecIO, which is what the
test suite uses; `-DUSE_TECIO=OFF` skips the TecIO build.

The timing report's cycle counter is IGLOO's only C source: `-DIGLOO_CYCLES=ON` (the default)
builds it when a C compiler is found; `-DIGLOO_CYCLES=OFF`, or no C compiler, leaves the report with
wall time only. A parent project that adds IGLOO's directory (hydra-MI2) skips the option and builds
no C.

!!! note "`bin/IGLOO` is the copy of the last tree built"
    Each build tree links its own `<tree>/bin/IGLOO`, which its tests run, and publishes a copy to
    `bin/IGLOO` whenever it relinks. `cmake --build <tree>` with nothing to recompile publishes
    nothing, so after builds in several trees check which one `bin/IGLOO` is:

    ```bash
    ldd bin/IGLOO | grep -c libmpi        # 0 = serial, >0 = MPI
    rm -f build/verif/bin/IGLOO && cmake --build build/verif -j 8   # republish the serial tree
    ```

## Memory per rank

Every rank, and every thread team inside it, shares one copy of each array below; every rank
holds all of them. Real (8-byte) values per block of `Ni × Nj × Nk` cells, with `N³ = Ni·Nj·Nk`
and `(N+k)³ = (Ni+k)(Nj+k)(Nk+k)` (on a single-layer 2D block the `k` factor of the dual and
ghost-ringed arrays is 1); `nsc` gas species, `nm` materials, `nfam` families (Σ groups);
`S = 1` with source output, `E = 1` with Eulerian output (`out-file`).

| arrays | gas-order 2 | gas-order 1 |
|---|---|---|
| gas fields: density per species, velocity, temperature, five property arrays | `(nsc + 9) (N+2)³` | `(nsc + 9) N³` |
| accumulators at the solve shape: mass per material, momentum, energy; per family density, number, velocity, temperature | `[(nm + 4) S + 6 nfam E] (N+1)³` | `[(nm + 4) S + 6 nfam E] N³` |
| geometry block: nodes, centres, edge lengths, minimum edge, cell volumes; octant volumes and dual weights | `4 (N+1)³ + 16 N³` | `3 (N+1)³ + 8 N³` |
| gas block: dual nodes, dual volumes | `3 (N+2)³ + (N+1)³` | `3 (N+1)³` |

During `finalize` at gas-order 2 the cell-shaped results are built beside the dual-shaped
accumulators, `[(nm + 4) S + 6 nfam E] N³` more, and the mollifier adds two (source) or one
(Eulerian) cell-sized scratch arrays. `[IGLOO-IO] timers = on` prints the allocated totals
of the first three groups as the `sizes` line, gas / geometry (the last two rows) /
accumulators: the `timing-report` gate checks that line against this table.

Worked example, `standard/vie-plait` (one block of 120 × 50 × 5 cells, gas-order 2, `nsc = 1`,
`nm = 1`, source output only): `N³ = 30000`, `(N+1)³ = 37026`, `(N+2)³ = 44408`; gas
`10 × 44408 = 444080`; accumulators `5 × 37026 = 185130`; geometry `(4 × 37026 + 16 × 30000) +
(3 × 44408 + 37026) = 798354`; together 1427564 values, 10.9 MiB per rank, which is what the run
prints. At gas-order 1 the same totals hold on `infrastructure/coupled-body`
(60 × 5 × 5, source and Eulerian output, one family): gas 15000, geometry 25176, accumulators
16500. On a 200³ block with one species, material and family and both outputs (gas-order 2) the
table gives about 82 M gas, 89 M accumulator and 193 M geometry values — 2.7 GiB per rank,
about half of it geometry.

## Known limits

- **Setup is replicated, except the Tecplot read**: rank 0 reads the gas file in one pass, its
  values converted on rank 0's OpenMP threads (`IGLOO_Mod_TecASCII`;
  [the gas file](../user/gas-field.md#the-gas-file)), and broadcasts the field (`mpi_bcast_orion`: names, solution time, block dimensions, mesh and variables);
  every rank then builds the blocks, the geometry and the pinning itself, and the other ranks
  busy-wait while rank 0 reads. The box of [Measured performance](#measured-performance)
  (3 M cells, ASCII) reads its gas in 16.60 s on one core, 2.11 s at 1 × 80, 2.84 s at 4 × 20 and
  12.58 s at 40 × 2 (rank 0 on two cores), the broadcast to the other ranks included where there are
  several; with ORION's reader (`IGLOO_TEC_FAST=0`) in 177–178 s at up to four ranks and 210 s at
  forty. Its parcel loop takes 39.4 s at 4 × 20.
- **The grid output is written by rank 0 alone**, after the cross-rank sum: a stream writer
  formats the mesh and the fields from the solver's arrays, many values per internal WRITE on
  rank 0's OpenMP threads, and writes large blocks
  ([Field output](../user/reference/output-files.md#field-output)); with several ranks the phase then merges the
  ranks' particle files (the box: its exit records) into one file. The box's source and Eulerian
  fields take 31.53 s on one core and 5.75 s at 1 × 80 (one rank, no merge); at 4 × 20, the merge
  included, 3.82 s with `OUTPUT/` on `/dev/shm` and 6.84–7.12 s on `/data_fast`, a file system
  other jobs share. With ORION's writer
  (`IGLOO_TEC_FAST=0`) they take 105–106 s at up to four ranks, of a sweep of 149 s at 4 × 20;
  with ORION's reader too, the gas read and the grid write take 283 of the 331 s of its fastest
  split.
- **Memory does not scale**: every rank holds the full mesh, gas field and accumulators
  (see [Memory per rank](#memory-per-rank)). Breaking that wall would need shared-memory windows
  (`MPI_Win_allocate_shared`) or genuine domain decomposition — neither is implemented.
- **Block mode refuses some partitions** (an owner map, `set_block_owner`), at set-up, on every rank:
  - a chimera (102) overlap between blocks of two ranks: the blocks of an overlap must have one owner;
  - a 103 connection between blocks of two ranks;
  - at gas order 2, a partition in which a ghost node of a block reads a cell of another rank's block outside the
    two cell layers next to the face the two blocks share. Each rank is handed only those two layers. The ghost
    nodes along the edge of a face read past that edge, so this happens in two cases: the block behind the face is
    longer along it than the face (it reaches past the face's edge), and a face meets more than one block.
    Example of both: one block's face split between two blocks that meet each other along the face. Each of the two
    sees a neighbour longer than its own face, and the first block sees two neighbours. The two blocks must be on
    one rank; on two different ranks, the ghost nodes where they meet read the first block's cells behind the other
    one's part of the face. The rank that finds such a node names the block, the ghost node and the block it reads,
    and every rank stops.

  The same mesh is accepted under a map that puts those blocks on one rank. A run without a map, or on one rank,
  refuses neither.
- **Block mode's record word** holds a parcel's group and the rank faces it has crossed in a steady run: a material
  with more than 1023 groups, and a parcel that crosses more than 1023 rank faces, stop every rank.
- The parallelization is **one-way**: the gas field is steady and read-only within a sweep.
  Two-way coupling would need the accumulators fed back, which changes the communication
  pattern entirely.

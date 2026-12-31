# `tests/mpi/` — hybrid MPI + OpenMP cases

Registered **only** when the build has MPI. `USE_MPI` defaults OFF, so a plain `./test.sh all` does
not see these tests at all and is unchanged by their existence.

```bash
# From tests/. USE_MPI=ON builds and tests build/mpi; build/verif is left alone. TecIO OFF skips
# building ORION's teciompi; with TecIO ON the MPI build links it.
USE_MPI=ON ./test.sh mpi -- -DUSE_TECIO=OFF
```

For an output-heavy run by hand, put `OUTPUT/` on tmpfs: `ln -s /dev/shm/$USER/<case> OUTPUT` (after
`mkdir -p` of the target); `tests/tools/mpi_scaling_smoke.sh` takes the same choice as `OUTPUT_DIR=/dev/shm/$USER`.

Each build tree links its own `IGLOO` and `DocGen` into `<tree>/bin/`, and its tests run those: the MPI
tests run `build/mpi/bin/IGLOO`, the serial ones `build/verif/bin/IGLOO`. `bin/IGLOO` and `bin/DocGen` are
copies of the last tree built (a build that relinks publishes them; `test.sh` publishes the tree it
tested), so `./test.sh all` after an MPI run leaves them serial again. After a build by hand:

```bash
rm -f build/verif/bin/IGLOO build/verif/bin/DocGen && cmake --build build/verif -j 8   # republish the serial tree
ldd bin/IGLOO bin/DocGen | grep -c libmpi                     # 0 = both serial
```

⚠ `cmake --build build/verif` **on its own is a no-op** when no source changed since that tree's last
build: nothing relinks, nothing is published, and `bin/IGLOO` stays whatever another tree put there.
Always check `ldd`, never infer from a successful build.

That trap is exactly why every case here asserts the solver reported the rank count it was launched
with. Measured, three runs out of three: a **serial** binary under `mpiexec -n 4` exits 0 and
`drag-stokes/check.py` **PASSES** — four independent full sweeps writing over one another's output,
green, nothing decomposed. Without the witness this whole directory would be a vacuous gate.

## What is here

| test | ranks | what it adds |
|---|---|---|
| `mpi-drag-stokes` | 2 | simplest path; closed-form oracle |
| `mpi-conv-nu` | 4 | heat transfer, 4 ranks |
| `mpi-khrt` | 4 | 241 children — the child-ID census; the oracle reads the child count out of the solver log |
| `mpi-khrt-plane` | 4 | `khrt-plane`'s oracle on the merged planes file: a child is born, integrated and recorded on its parent's rank, the four planes shards are merged into one `planes-A.dat`. RED with the planes stream left out of the merge: no `planes-A.dat`, four shards; rank 0's shard alone carries 7/25 of the flow through every plane (P1 rel 0.72) |
| `mpi-khrt-deep` | 4 vs 1 | `khrt-deep`'s deck (`tests/breakup/khrt-deep/check.py`): children to the fourth generation, the IDs above 99 999 999, the depth cap on every rank; the 4-rank run's particle files byte for byte the one-rank run's, its `source.tec` within $10^{-12}$ of its scale |
| `mpi-bc-center-2grp` | 4 | two groups (`ngroups=2`): the rank-file merge across groups (the parcels' blocks by group, then ID, each group's zone line ahead of its blocks in the exit file), which `mpi-two-fam-bc-2blk-ord2-dual-np3` runs too |
| `mpi-birth-ids` | 2 vs 1 | `exchange-birth-ids` (`tests/coupling/exchange-birth-ids/check.py`, symlinked): its legs of the largest IDs 10 000 000 and 100 000 000 at 2 ranks, one birth on each, the rank witness; every merged file of the 0-group line byte for byte the one-rank file: the ID width is chosen from counts every rank holds, never from the IDs a rank drains |
| `mpi-two-mat` | 4 | `nm=2`, as `mpi-consistency-two-mat` and `mpi-repeat-two-mat`: six shards merged per sweep, two `sourceMass` slots, two euler families reduced |
| `mpi-timing-report` | 4 | the `[IGLOO-timing]` report (`timers = on`): the per-rank gather, one line and the strided parcel count per rank |
| `mpi-psd-table` | 4 | `psd-table`'s Kolmogorov-Smirnov and Anderson-Darling oracle on the merged output: the size-distribution file loaded and sampled on every rank |
| `mpi-two-fam-bc-2blk-ord2-dual-np3` | 3 vs 1 | gas-order 2 across a 101 face (`two-fam-bc-2blk-ord2-dual`'s `INPUT/` and `input.ini`): the dual cells of the interface vertices are combined after the cross-rank sum. Its own `check.py` runs the same binary on one rank into `ref-serial/` and holds the 3-rank run to it: the file set, the `.dat` multisets, the `.tec` fields within 1e-12 of the scale, the routing line |
| `mpi-consistency` | 1 vs 4; 4 at 1 and 5 threads | the cross-rank-count and cross-thread-count gate (below) |
| `mpi-consistency-two-mat` | 1 vs 4; 4 at 1 and 5 threads | the same gate (same `check.py`, symlinked) on the `nm=2` fixture |
| `mpi-consistency-psd` | 1 vs 4; 4 at 1 and 5 threads | the same gate on `psd-table`'s 20 000 parcels, whose diameters are drawn from a tabulated law (below) |
| `mpi-consistency-residue` | 1 vs 4; 4 at 1 and 5 threads | the same gate on `burn-box-residue`: each burnout residue lives on the rank of its parent, at an index the ownership filter knows nothing of, so its ID (the group's offset plus its parent's ID), rows and exit record and the source field must not depend on the decomposition; its own `check.py` imports the shared one and adds the product's banner, which must count the 25 residues over every rank. RED with a rank-local residue counter: the product's three files differ as multisets at every 4-rank arm; RED with the banner's count left rank-local: 7 at 4 ranks while every file comparison passes |
| `mpi-consistency-chimera` | 1 vs 4; 4 at 1 and 5 threads | the same gate on `chimera-2blk-mollify` (two overlapping blocks joined by chimera faces, the field mollifier on): the overlap mirror copies each block's deposits into the other after the cross-rank sum, so the fields and the root's mirrored-total lines (axis 5) do not depend on the decomposition. RED with the mirror ahead of the cross-rank sum: every field still passes (the mirror is linear), the root's totals are 0.30 of the 1-rank values at every 4-rank arm |
| `mpi-consistency-chimera-shift` | 1 vs 4; 4 at 1 and 5 threads | the same gate on `chimera-2blk-shift-mollify` (block 2 shifted by half a cell): the same RED, 0.30–0.31 of the 1-rank totals; the records of the cells the other block's boundary cuts are summed across the ranks with the fields, RED with them left rank-local: `euler1.tec` 1.9e-2, `source.tec` 6.9e-5 of the scale, block 2's mirrored `Fx` −4.261e-3 against −4.359e-3 at every 4-rank arm |
| `mpi-atomic-output` | 2 | a shard (rank 1's) or the merged file that cannot be written: the ranks agree on the shards' status, the root warns once and keeps the previous file (no shard left), or keeps both shards when the merge failed; the same for a time-accurate run in block mode (`stepdrive`): its merged snapshot, under `atomic-output = false` too, the shard of its exit record (the step's rows dropped), the exit record replaced whole at its first step, begun again at the next step after that failed (no byte left of it in place: a file removed, a link kept with its target emptied), appended to in place by a continued run, cut back by the root after a step whose merged rows do not fit, its length unknown to the saves after a cut-back that fails, and the population file's status on both ranks ([`atomic-output/INFO.md`](atomic-output/INFO.md)) |
| `mpi-ta-refuse-ranks` | 2 | a time-accurate run (`[IGLOO-Numerics] time-accurate = true`, deck A) without an owner map refused at set-up: the rank witness, a non-zero exit (128 from Intel MPI's `mpiexec`), the stop's payload `IGLOO: [IGLOO-Numerics] time-accurate = true runs on one MPI rank`, nothing placed. RED with the check removed: the run passes set-up and stops later on another message (exit 128, the payload missing) |
| `mpi-determinism` | 1, 3, 4 | the rank-order cross-rank sum: grid bytes at n = 3 and 4 independent of the collective algorithm (below) |
| `mpi-repeat-<case>` (14) | 2 | every `repeatability/` case but `burn-box-residue` and `chimera-shift` (their rank side is `mpi-consistency-residue`'s and `mpi-consistency-chimera-shift`'s) under `mpiexec`: the two-sweep harness (`setup_static`, then `reset_state` + `solve` + `writeout` per sweep) with the rank witness on every log, `check_twosweep.py` unchanged; the gas-refresh cycle on `drag-stokes`, `drag-stokes-time-end` (the exit code's reset: sweeps that end inside, at the outlet, inside), `vie-plait` and `swirl-wedge` |
| `mpi-handover` | 3, 4 | block mode: the packet exchange bit for bit in source-rank order, deck-free, and a second round with a silent rank and packets of unequal lengths (`block-handover/INFO.md`) |
| `mpi-block-refuse-chimera` | 2 | block mode: a chimera (102) face whose donor block another rank owns, refused at set-up; the same deck with both blocks on one rank sets up |
| `mpi-block-refuse-map` | 2 | block mode: an owner map of the wrong length, naming a rank outside the run, differing between ranks, given to some ranks only, or given after `setup_static`, refused on every rank |
| `mpi-ghost-junction` | 2 to 5 vs 1 | block mode, gas order 2: each owned block's ghost ring, bit for bit the one-rank ring, where one face meets the blocks of two other ranks (flat, curved, one layer thick with a wall and a symmetry plane beside it) and where four blocks meet, under every map, a rank that owns no block included, the other ranks' gas poisoned or not (`block-ghost-junction/INFO.md`) |
| `mpi-block-pin` | 2 vs 1 | block mode: every rank pins every block as one rank does, the inflow cells' flow from each block's owner (three decks, the one with `mdot-max` and a gas that differs cell by cell under both maps, one where rank 0 owns no block) |
| `mpi-partner-gas` | 2 vs 1 | block mode, gas order 2: each owned block's ghost ring across a 101 face and a 201 pair, the other rank's gas poisoned, bit for bit the one-rank ring (three decks, one with curved faces) |
| `mpi-ta-rank-<deck>` (9) | 2, 3 and 4 vs 1 | time-accurate block mode: decks `101`, `201`, `two-faces`, `offer`, each also at gas order 2, and `tee-ord2` (a face met by two blocks of other ranks, the gas changed at every stage) (`coupling/ta-rank-*/INFO.md`) |
| `mpi-ta-rank-wall` | 2 and 4 vs 1 | time-accurate block mode: the wall file and window, a run continued from inside a window, the merged snapshot of an empty shard, of no parcel and right after a hand-over, a parcel lost in a slot another parcel freed, a parcel read into a used slot |
| `mpi-ta-rank-inj`, `-restart`, `-stop`, `-face` | 1, 2, 4 | time-accurate injection in block mode: the release train, a restart from 2 ranks onto 4, the refusals, the ID limit, releases that cross a rank face in their first step, the exit file's order |
| `mpi-ta-rank-wedge` | 2 vs 1 | time-accurate block mode on an axisymmetric wedge: the walk across blocks and planes, a release in rank 1's block |
| `mpi-ta-rank-record-cut` | 2 | time-accurate block mode: a continued run's exit and release records cut by the root to the population file's save, the one-go files byte for byte (text and binary, two materials); a refusal stops every rank alike before any file changes; a record whose begin failed is begun anew ([`../coupling/ta-rank-record-cut/INFO.md`](../coupling/ta-rank-record-cut/INFO.md)) |
| `mpi-ta-refuse-inside` | 2 | time-accurate block mode refuses `next_step` and `relaxation_time` inside a step |
| `mpi-steady-rank-101`, `-ord2` | 2 and 4 vs 1 | steady block mode: a channel of 2 blocks (4 on the twin), every parcel across each rank face; from sweep K + 1 on every particle file and the source field the 1-rank sweep's; a changing gas, rows by distance, the Eulerian moments switched on and off between sweeps, an offer and a removal posted by one rank only, one kind alone at gas order 2, both refused in another rank's block (`mpi/steady-rank-101/INFO.md`) |
| `mpi-steady-rank-injmove` | 2 and 4 vs 1 | steady block mode: a pinned parcel whose injection point lies in another rank's block, handed at time 0 |
| `mpi-steady-rank-tee` | 2 and 3 vs 1 | steady block mode at gas order 2: a face met by two blocks of other ranks, an inlet before it; from sweep K + 1 on every particle file and the source field the 1-rank sweep's, the other ranks' gas poisoned; a gas changed between sweeps (`steady-rank-tee/INFO.md`) |

Each variant directory **symlinks** its parent case's `INPUT/`, `input.ini` and `check.py` (`consistency-residue`
imports the shared `check.py` and adds one assertion). The oracle is therefore the same inode as the serial case's — "the oracle passes unmodified" is not a claim to
audit, it is the same file. Private directories rather than a `RESOURCE_LOCK` on the serial case's
`OUTPUT/` (the `repeatability/` pattern): a private dir cannot race the serial variant at all, and it
lets the two run concurrently under `ctest -j`.

## Why `mpi-consistency` exists

The variant cases prove each case's own oracle still passes under `mpiexec`. That is necessary
and not sufficient: an oracle checks **physics**, and most of what MPI can break here is not physics.
`mpi-consistency` runs the same binary at 1 and 4 ranks (the ctest thread count, 2), then at 4 ranks
with 1 and with 5 threads per rank, and compares every run with the 1-rank run on five axes:

1. **Witness** — the 4-rank run reports `MPI ranks = 4`; the 1-rank run must not print the banner at
   all (it prints only when decomposed, which is what keeps serial and `-n 1` byte-identical).
2. **Layout** — no `.rank<r>.dat` shard survives, and total line count and `Zone` count match n=1.
   This axis is load-bearing: a merge that duplicates the zone header per rank leaves a case's own
   `check.py` **passing** (measured by falsification).
3. **Particle streams** — every merged `.dat` **byte for byte** the 1-rank run's: each rank writes its
   parcels' blocks in parcel order and indexes them (group, parcel ID, offset, length); the root rank
   gathers the indices and places every block by group and ID, which is the 1-rank file's order.
4. **Grid fields** — `.tec` on **scale-relative** error via [`tools/compare_tec.py`](../tools/compare_tec.py),
   never a per-value relative error. See that file for the measurement behind the choice.
5. **Chimera mirror** — on a mesh with chimera faces, the root's `chimera overlap: block b mirrored source`
   lines equal the 1-rank run's, each value within 1e-12 of the line's largest: the totals are what the
   mirror copied, and they are the 1-rank totals only when the mirror acts on the rank-summed fields.

Plus an integration criterion, because two runs that both produced nothing would agree perfectly: the
records of all of a run's `.dat` files together must span more than 1e-9 m in x (on a fixture one cell
long, a parcel's injection row and its exit lie in different files).

The thread arms exist because rank invariance holds by construction (per-parcel RNG streams), and a
defect that depends on the thread count would leave every rank-count arm at a fixed thread count
green. Measured: a deposit perturbation keyed on the team size (identity at 2 threads) fails the
4 x 1 and 4 x 5 arms on every `.dat` and both `.tec` fields while 1 x 2 and 4 x 2 stay
identical.

## A tabulated injection law under MPI

Every rank pins the whole population at setup and draws each parcel's injection diameter from the
size-distribution law at pin time (one stream, seeded identically on every rank); the ownership filter
acts later, at integration. A per-rank seed would give every rank a valid sample of the law, but a
different one: the merged output would still pass `psd-table`'s statistical oracle, and only a comparison
with the 1-rank run sees it. Hence both: `mpi-psd-table` (the oracle on four ranks) and
`mpi-consistency-psd` (the files against one rank). RED with the seed offset by the rank
(`initRandomSeed(rng_seed + mpi_rank_)`): `mpi-consistency-psd` fails at every 4-rank arm on the
trajectory file (the first rows of the 15 000 parcels owned by ranks 1 to 3 differ; the exit records
carry no diameter), while `mpi-psd-table` stays green (D_n 5.1e-3 against 1.4e-2, A² 0.33 against 5.97).

## The two-sweep cases under MPI

`igloo_twosweep_case_mpi` runs `build/mpi/tests/twosweep` under `mpiexec -n 2` in `mpi/repeat-<case>/`,
which symlinks `repeatability/<case>/INPUT` and `input.ini` (so the serial and MPI variants never share
an `OUTPUT/`). What only a second sweep under MPI can see: the accumulators are deallocated every
sweep and reduced at the shape `solve` allocates; the sweep tag is part of every shard name the merge
consumes; `nactive`/`nparticles` are rank-local after a solve and are restored from the pin-time
census. The witness is load-bearing here too: a serial `twosweep` under `mpiexec -n 2` runs two
independent copies and `check_twosweep.py` passes on their output; only the missing `MPI ranks = 2`
line fails it. Removing the barrier at the top of `writeout` turns nothing red: the cross-rank sum in
`solve` already waits for every rank, after each has closed its shards.

## Why `mpi-determinism` exists

The ranks' partial grid sums are added in rank order, so at a fixed rank count the `.tec` files
are the same bytes whatever the MPI library does. The gate runs the 1672-parcel vortex cloud
(`standard/vortex-cloud-st1`, symlinked) at n = 1, then at n = 3 and n = 4 twice each, once with
the library's default collectives and once with its ring allreduce (`I_MPI_ADJUST_ALLREDUCE=8` for
Intel MPI, `OMPI_MCA_coll_tuned_use_dynamic_rules=1` with `OMPI_MCA_coll_tuned_allreduce_algorithm=4`
for Open MPI; each library ignores the other's variables), all at one thread per rank, and asserts the pair byte-identical, every `.dat` byte-identical to n = 1's and the
`.tec` within the scale-relative 1e-12 of n = 1. The fixture matters: in the box cases each cell
row is fed by one or two parcels, so no reduction order can move a printed digit there; in the
vortex cloud every cell on the cloud's path is fed by parcels of every rank. A library
reduction fails it: with `MPI_Allreduce`, under Intel MPI 38 values of `source.tec` at n = 3 and
45 at n = 4 change between the two algorithms (5.1e-20 of field scale); under Open MPI 4.1.3, 56
values at n = 4 (its default there is Rabenseifner's algorithm; at n = 3 its default is the ring and
the pair agrees), and with the Intel variable alone the Open MPI pair is a plain rerun and passes.

## Comparison rules (measured, not chosen)

Changing the rank count re-partitions the `!$OMP ATOMIC`-accumulated grid sums, and FP addition is not
associative — so `.tec` needs a tolerance while `.dat` does not. Measured floors on `sprop2`:
`.tec` bit-identical across n=1,2,4 on coupled-body / khrt-e2e / db-2daxi, 1.8e-23 of field scale on
vie-plait; `.dat` byte-identical (the merge reproduces the 1-rank order). A serial-binary-vs-`mpiexec -n 1` comparison
spans two different *builds* and carries the separate ≤4e-15 build-generation floor — compare one
binary against itself.

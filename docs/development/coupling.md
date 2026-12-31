# Coupling with other solvers

IGLOO tracks parcels through a gas it does not change. A parent code (hydra, for one) couples it to the gas and to
other phases. Everything the parent sends to IGLOO or reads from it goes through one module,
`src/lib/coupling/IGLOO_Mod_Exchange.f90`, besides the `obj_IGLOO` sweep calls. The parent never reads IGLOO's
arrays itself.

---

## The channels at a glance

```mermaid
flowchart LR
    D["Donor<br/>gas or another phase"]
    A["Mass to absorb<br/>add_absorption_rate"]
    B["New parcels<br/>add_birth_rate"]
    Q["Mass taken off<br/>add_removal_rate"]
    P(("IGLOO<br/>parcels"))
    X["Mass, momentum, energy<br/>exchange_rate, gas_rate"]
    T["Processed mass and its state<br/>track_processed"]
    G["Gas"]
    R["Receiver<br/>another phase"]
    D --> A --> P
    D --> B --> P
    P --> X --> G
    P --> T --> R
    P --> Q --> R
```

Read it left to right: what comes into the parcels, then what leaves them. The carried material a burning drop
deposits on itself, and gives up at burnout, stays inside the parcels; `exchange_rate` reports it too.

| Direction | Channel | Call |
| :--- | :--- | :--- |
| IGLOO → gas | the mass each material gives the gas (evaporation, burning), net | `exchange_rate` |
| IGLOO → gas | the momentum and energy all parcels give the gas | `gas_rate` |
| within a parcel | the carried material the burning deposits on the parcels, and the carried material they give up at burnout | `exchange_rate` |
| IGLOO → any phase | the mass the process takes off a material, with the velocity and temperature it leaves at | `track_processed`, then `exchange_rate` |
| any phase → IGLOO | mass offered to the parcels of a material in a cell; they absorb it | `add_absorption_rate`, `absorption_packet` |
| any phase → IGLOO | new parcels of a material born in a cell | `add_birth_rate` |
| IGLOO → any phase | mass taken off the parcels of a material in a cell, as whole droplets | `add_removal_rate`, then `exchange_rate` |
| gas → IGLOO | how a material reads the gas around its parcels from the species of the gas blocks: its vapour, or the oxidiser of its burning | `set_gas_fraction`, once |

All rates are per second and per cell, the cell's total (no volume factor): kg/s, N, W.

`set_gas_fraction(igloo, m, a, b, why)` gives material `m` one pair of weights per gas species. The parcels then read
$x = \sum_s a_s \rho_s / \sum_s b_s \rho_s$ from the species densities of the gas blocks; the order-2 sampling
interpolates it between the nodes as it does the temperature. An evaporating material reads the mass fraction of its
vapour ($a = 1$ on the vapour, $b = 1$): its drops stop evaporating where the gas is saturated. A `Beckstead` material
reads $X = \sum_s w_s X_s$ ($a_s = w_s/M_s$, $b_s = 1/M_s$) and burns at `K-burn` $X$. Without the call a material
sees a dry gas and $X = 1$.

---

## A coupling sweep

```mermaid
sequenceDiagram
    participant P as Parent
    participant I as IGLOO
    P->>I: setup_static (once)
    P->>I: track_processed (once per material it needs)
    loop every coupling iteration
        P->>I: clear_import_rates
        P->>I: add_absorption_rate, add_removal_rate, add_birth_rate
        P->>I: reset_state(gas)
        P->>I: solve
        P->>I: exchange_rate, gas_rate (per cell, per material)
        Note over P: gives the gas what IGLOO gave it,<br/>takes from each donor what IGLOO absorbed,<br/>gives each receiver what IGLOO lost
    end
```

Offers and births stay until `clear_import_rates`: a parent that sets them again every iteration clears them first.

Under an owner map ([Block mode](parallelization.md#block-mode)) a sweep integrates each parcel's path one
rank-to-rank piece per sweep: what `exchange_rate` and `gas_rate` return equals the one-rank run's from the
(K + 1)-th sweep after the gas, the births, the offers, the removals or the switch of the Eulerian moments last
changed, K the most rank faces one trajectory crosses, which root's hand-over line prints as the most of one parcel
since set-up: with m that number as the line stands after the sweep judged (0 before any hand-over), at least
m + 1 sweeps since that last change is a safe test that they are the one-rank run's, late at times, never early
([how to get K](parallelization.md#rank-invariance-is-the-hard-part)).
A material that absorbs from an offer or loses mass to a removal is the exception: its sweeps iterate the mass held in
the sweep before, which block mode runs with that lag, so they meet the one-rank sweeps at the converged state only. A
parent that tests the coupling for convergence compares sweeps from that one on.

---

## What a coupler reads

`exchange_rate(igloo, m, b, i, j, k)` returns material `m`'s exchange in geometry cell `(i, j, k)` of block `b`:

| Field | Unit | Meaning |
| :--- | :--- | :--- |
| `mass` | kg/s | the mass the parcels give the gas, net |
| `carried_in` | kg/s | the carried material the burning deposited on the parcels |
| `carried_out` | kg/s | the carried material the parcels gave the gas when they burnt out |
| `processed` | kg/s | the mass the process (burning, evaporation) took off the parcels, when the material is tracked |
| `tracked`, `u`, `T` | –, m/s, K | the velocity and temperature the processed mass left at, weighted by the mass processed |
| `absorbed(5)` | kg/s, N, W | what the parcels absorbed: mass, momentum (3), energy |
| `removed(5)` | kg/s, N, W | what a removal took off the parcels: mass, momentum (3), energy |

`gas_rate(igloo, b, i, j, k)` returns the momentum (1:3) and energy (4) all parcels gave the gas in the cell.

For a burning drop that carries what it forms, the metal burnt in the cell is
`mass + carried_in - carried_out` ([Rows of the mass source](../theory/physics/coupling.md#rows-of-the-mass-source)).
What the parcels absorbed is not in `mass`, `gas_rate` or the gas's books: it came from the donor. Nor is what a
removal took off them: it goes to the receiver.

### The state of the processed mass

A coupler that turns the processed mass into something else (the smoke of a burning drop in an Eulerian solver,
the vapour of an evaporating one) needs the state it leaves at. `track_processed(igloo, m, why)` asks for it, from
the next sweep on. IGLOO then weights the parcels' velocity and temperature by the mass processed over each cell
residence, step by step. The new phase is the coupler's. IGLOO holds one of its constants for it: `d-gen` of the
material's constants (`d-gen`), the diameter the generated drops are born with, which `gen_diameter(igloo, m)` returns
(0 when the row gives none). IGLOO itself does not use it.

---

## Receiving mass

Mass can come to IGLOO's parcels from the gas (condensation) or from any other phase (collection). It enters in
one of two ways.

### Absorbed by the parcels in a cell

```mermaid
flowchart TD
    A["offer in cell c, material m<br/>mass M, momentum, energy"] --> B{"did material m's parcels<br/>hold mass in c last sweep?"}
    B -- "no (first sweep)" --> Z["nothing absorbed"]
    B -- "yes, held mass H" --> C["each droplet takes<br/>dm = (M / H) m T_stay<br/>at the end of its residence"]
    C --> D["its velocity and total energy<br/>mix with the offer's"]
    D --> E["absorbed(5): what was taken in c<br/>the parent removes it from the donor"]
```

A parcel absorbs its share of the offer: the part of the mass its material held in the cell during the last sweep.
A droplet of mass $m$ that stays $T_\mathrm{stay}$ in the cell takes

$$
\delta m = \frac{M}{H}\,m\,T_\mathrm{stay},
$$

with $M$ the mass offered per second and $H$ the mass the material held there last sweep. Summed over the parcels
this is $M$ once the held mass settles; the first sweep after an offer absorbs nothing, and the next ones converge
to the offer in a few sweeps (the suite measures, at either gas order, 3 % off at the second sweep and 0.06 % at the
third, in all and in each row of cells the drops cross). The droplet's velocity and total energy mix with the
offer's, so mass, momentum and energy are conserved exactly:

$$
\mathbf u' = \frac{m\,\mathbf u + \delta m\,\mathbf u_\mathrm{in}}{m + \delta m}, \qquad
h' + \tfrac12|\mathbf u'|^2 = \frac{m\,(h + \tfrac12|\mathbf u|^2) + \delta m\,e_\mathrm{in}}{m + \delta m}.
$$

`absorption_packet(igloo, m, mass, u, T)` builds the offer $[M, M\mathbf u, M e_\mathrm{in}]$ in material `m`'s own
enthalpy datum. The absorbed amounts are kept per geometry cell, apart from the smoothed source fields, so the
parent removes from each donor cell exactly what was taken there.

**Offered and held.** What is *offered* in a cell is $M$: the offers of the cell for the material, added up until
`clear_import_rates`. What a material *holds* in a cell is the mass of its droplets there, on average over the sweep:
each parcel adds its number rate times its droplets' mass times its residence in the cell, $\dot n\,m\,T_\mathrm{stay}$
[kg]. $H$ is last sweep's. Both are kept per geometry cell, the cell the parcel stays in: at `gas-order = 2`, where
the gas is read on the dual mesh, a parcel of a material that absorbs or is removed from is followed through the
geometry cells at every step, so its residence is booked in each cell it crosses. Those stops write no trajectory
row: a parcel's rows are the same whether an offer is posted or not.

Parcels that can absorb: inert drops (model 1), evaporating drops (models 2, 4) and burning drops (model 5). The
call refuses, in plain words, a material whose parcels keep a fixed mass (breakup without evaporation, model 3),
freeze (models 6, 7) or carry a second material (model 8).

### Born as new parcels

`add_birth_rate(igloo, m, b, i, j, k, mass, u, T, d, why)` adds one stream of new parcels of material `m`, born at
the centre of the cell with velocity `u`, temperature `T` and diameter `d`. Births go to a **born-only** material:
a line of the phase file with no injection groups. Such a line also holds the burnout residues of a drop that
carries it ([The burnout residue](../theory/physics/combustion/residue.md)); births come after the residues
(their IDs follow), and are integrated after every injected material. The steady sweep (`solve`) takes the births: in a
time-accurate run the call stops (`IGLOO: add_birth_rate: [IGLOO-Numerics] time-accurate = true takes no birth`).

---

## Taking mass off the parcels

`add_removal_rate(igloo, m, b, i, j, k, mass, why)` takes `mass` [kg/s] off the parcels of material `m` in a cell,
for the gas or for any other phase (a transfer to an Eulerian solver, for instance). It works as absorption does, in
reverse. Each parcel gives up its share: a fraction

$$
f = \frac{M}{H}\,T_\mathrm{stay}
$$

of its droplets, at the end of its residence, with $M$ the mass asked per second and $H$ the mass the material held
in the cell last sweep. The droplets leave whole, at their own velocity and temperature, so the droplets left are
unchanged: only the parcel's number and mass flux drop by $f$. A parcel whose share reaches all of it leaves the run.
The first sweep after a request takes nothing, and the next ones converge to it as absorption does.

`exchange_rate`'s `removed(5)` reports what left, per geometry cell: the coupler gives it to the receiver. Every
model can lose droplets this way, since a removal changes no droplet's state. Requests add up until
`clear_import_rates`.

---

## Refusals

Every setter returns `why`: empty when accepted, otherwise the reason in plain words, and nothing changes (but
`add_birth_rate` in a time-accurate run, which stops). For instance:

| Call | Refused when |
| :--- | :--- |
| `track_processed` | the material neither burns nor evaporates |
| `add_absorption_rate` | the cell is outside its block, the mass is not positive, the parcels cannot absorb (above), or in block mode another rank owns the block |
| `add_removal_rate` | the cell is outside its block, the mass is not positive, or in block mode another rank owns the block |
| `add_birth_rate` | the material is injected, breaks up into children, or the mass, diameter or temperature is not positive |

---

## A minimal coupler

```fortran
use IGLOO_module,       only: obj_IGLOO
use IGLOO_Mod_Exchange, only: exchange_t, material_id, exchange_rate, gas_rate, &
                              absorption_packet, add_absorption_rate, clear_import_rates

type(obj_IGLOO)  :: igloo
type(exchange_t) :: x
character(len=:), allocatable :: why
integer :: m

call igloo%setup_static(gas)
m = material_id(igloo, 'AL')
do iteration = 1, n
  call clear_import_rates(igloo)
  call add_absorption_rate(igloo, m, b, i, j, k, absorption_packet(igloo, m, 1.e-6_R8, u, T), why)
  call igloo%reset_state(gas)
  call igloo%solve()
  x = exchange_rate(igloo, m, b, i, j, k)   ! x%mass to the gas, x%absorbed(1) from the donor
enddo
```

The suite drives these calls the same way: `tests/coupling/test_exchange.f90`
([Coupling & Outputs](../vv/coupling.md#exchange-channels)).

---

## Embedding IGLOO

The sweep calls of `obj_IGLOO`, the one object that holds the state of a run. Its methods are listed in
[Code Structure](structure.md#top-level-object-obj_igloo).

When IGLOO is used as a hydra submodule, `obj_IGLOO%setup` accepts an optional `external_gas` argument of `type(orion_data)` (from the ORION library):

```fortran
use IGLOO_module,  only: obj_IGLOO
use Lib_ORION_data, only: orion_data
type(obj_IGLOO)  :: particles
type(orion_data) :: gas_field   ! provided by the hydra gas solver

call particles%setup(external_gas=gas_field)
call particles%solve()
call particles%writeout()
```

When `external_gas` is present, IGLOO copies the gas field directly from memory and skips reading a Tecplot file. The `gas-file` key in `[IGLOO-IO]` is then ignored. IGLOO does not participate in the gas time loop: each `solve` is one complete sweep of every particle from injection to exit through the frozen field.

A parent whose gas field evolves runs **repeated sweeps**. `setup` is a wrapper over two calls that the parent then makes separately:

```fortran
call particles%setup_static(external_gas=gas_field)   ! once: INI, mesh, BCs, pinning
do while (coupling)
  call particles%reset_state(external_gas=gas_field)  ! per sweep: re-import the gas, restore the pinned population
  call particles%solve()
  call particles%writeout()
enddo
```

`reset_state` restores every pinned particle to its injection state (same stochastic diameter draw every sweep) and re-imports the gas; it is not optional — `solve` refuses to run on a stale state. The source and eulerian blocks (`particles%source`, `particles%euler`) are valid between a `solve` and the next `reset_state`, which deallocates them. Output files of sweep $N > 0$ carry a `-sweep<N>` suffix; sweep 0 is untagged, so single-sweep runs keep the plain names. Under MPI the parent owns `MPI_Init`/`MPI_Finalize` and must pass `external_gas` identically on every rank (see [Parallelization](parallelization.md)).

### Which sweeps write

```fortran
call particles%set_output(write, tag)   ! before solve; in force for every later sweep until the next call
```

`write = .false.`: the next sweeps open no particle file and store no row, and `writeout` after them writes nothing;
the source, Eulerian and wall arrays, the exchange books and every line a sweep prints (its counters and warnings)
are those of the same sweep written (byte for byte at one thread): the rows' values and the scatter quantum are still
computed, and the rows are counted, so a parcel whose records of one file would pass 1 GiB stops the run as in a
sweep that writes ([Run control](../user/configure/run-control.md)). The checks of the particle files' own
bookkeeping run in a written sweep only, and so does the `[IGLOO-timing]` report (`[IGLOO-IO] timers = on`): the solves
without files are timed in the next written sweep's report. `write = .true.`: the sweep writes its particle
files and `writeout` its grid files, every name tagged with `tag` in place of `-sweep<N>` (`''` = untagged, so the
untagged files are then those of the last writing sweep, not of sweep 0). Without a call every sweep writes, sweep 0
untagged and the later ones tagged `-sweep<N>`. After a call the solver prints one line per sweep:
` [IGLOO] this sweep writes its files, tag "<tag>"` or ` [IGLOO] this sweep writes no particle or grid file`, and a
`writeout` after a sweep without files prints ` [IGLOO] writeout: the last sweep wrote no file`. A tag holds any
characters but `/`. Under MPI the parent passes the same arguments on every rank. A time-accurate run
([The step interface](#the-step-interface)) has no sweep: its outputs are those of its `writeout` calls, below.

hydra-MI2 calls it before every sweep. In loosely coupled steady cycles a sweep writes at every `[HYDRA-IO]
sol-dcoupling`-th coupling step counted over the run (MOSE and ICE write then too), at the end of every cycle and at
the end of the run; the tag is `''` with MOSE's `sol-overwrite = true` and on the run's last sweep, else `-` and
MOSE's output number for a write MOSE shares and a tag of hydra's choice for a write IGLOO alone makes. `writeout`
follows each writing sweep, before the next `solve`: the solver keeps the last sweep's choice only, so a writing sweep
followed by another `solve` before its `writeout` loses its grid files (under MPI, its `.rank<r>` shards stay).

After `solve`, hydra can also retrieve the instantaneous gas-coupling terms via `obj_IGLOO%getSourceTerms`, a pure function that evaluates drag force and heat transfer for a given local gas/particle state.

Under `gas-order = 2` the gas is interpolated on a dual mesh whose boundary cells reach one node past every
block face, and IGLOO fills that ring of ghost nodes itself at the start of each `solve` (see
[The gas ghost ring](../user/reference/connected-faces.md#the-gas-ghost-ring)). A parent that holds better values
for a face — the ghost cells of its own solver — hands them over between `reset_state` and `solve`:

```fortran
call particles%reset_state(external_gas=gas_field)
call particles%set_ghost_face(b, f, density, velocity, temperature, mil, kl, gam, R)   ! per face, per sweep
call particles%solve()
```

The arrays hold the values at the face's ghost nodes over its interior range: `density(nspecies, na, nb)`,
`velocity(3, na, nb)` and the scalars `(na, nb)`, with `(na, nb)` = (Ny, Nz) on faces 1–2, (Nx, Nz) on faces 3–4
and (Nx, Ny) on faces 5–6 (a one-layer block has no ring on faces 5 and 6). They replace IGLOO's own fill on that
face — the linear extrapolation, a wall's mirror, a symmetry plane's mirror ghost, the axis rule and, on a connected face, the interpolated values;
a node with a non-positive scalar falls back to the interior cell's values. The edge and corner nodes beside the
face are extrapolated from the provided values as from IGLOO's own, and on a connected face they are still
interpolated from the connected block unless their other face is provided too. `reset_state` drops every provided
face, so a parent provides them again for each sweep (under MPI identically on every rank, as the gas; under an
owner map on the rank that owns the block, the only rank where the call has an effect); a run that provides none is
unchanged.

## The step interface

With `[IGLOO-Numerics] time-accurate = true` the parcels persist and advance with the gas solver in physical time:
one shared step, taken stage by stage with the gas solver's Runge-Kutta rows ([A Shared
Step](../theory/numerics/time/shared-step.md)). The routines are those of `IGLOO_Mod_Step`
(`src/lib/coupling/IGLOO_Mod_Step.f90`); `igloo` is the `obj_IGLOO` of the run, set up once with `setup` (which
loads `[IGLOO-Parameters] population`); `reset_state` keeps the population and `solve` stops.

| Routine | Arguments | What it does |
| :--- | :--- | :--- |
| `logical function time_accurate(igloo)` | `igloo` in | the key |
| `subroutine set_time(igloo, time)` | inout, in | the run's simulation time [s] before the first step: the clock, and the time of every parcel a text population gave |
| `real(R8) function run_time(igloo)` | in | the run's clock [s]: every live parcel's time |
| `real(R8) function next_step(igloo, nStages)` | inout, in | the step IGLOO can take with `nStages` (1, 2 or 3) stages; it changes nothing but the offer and, between steps at `gas-order = 2`, the dual cell each parcel's first stage then uses; between steps it also rates the parcels the inlet sites release at this step's start (kept with the offer); inside a step (after a stage) it rates each parcel at its stage state, in the cell the next stage locates that state in, and releases none |
| `subroutine give_step(igloo, dt, why)` | inout, in, `character(:), allocatable` out | takes `dt` for the next step, `why = ''`, or says why not |
| `subroutine Shared_Step_Begin(igloo, nStages)` | inout, in | starts the step `give_step` took |
| `subroutine Shared_Step_Stage(igloo, k)` | inout, in | stage `k`: every parcel's rates at the stage's input state against the gas handed last, their deposit, the parcels' new state |
| `subroutine Shared_Step_Events(igloo)` | inout | after the last stage: each parcel's end-of-step cell, or its exit |
| `subroutine Shared_Step_End(igloo)` | inout | ends the step |
| `subroutine write_population(igloo, path, time)` | in, in, in | the population to exactly `path` (binary) at the run's clock; `time`, the parent's clock, must equal `run_time` |
| `subroutine read_population(igloo, path, time, why)` | inout, in, out, out | replaces the population from a text or binary file; `time` the binary file's time, then the run's clock (0 for text, whose parcels take the clock); a binary file whose parcel names a cell outside the mesh or lies outside its cell is refused |
| `subroutine take_removed(igloo, m, b, i, j, k, x)` | inout, in ×5, `type(removed_t)` out | what the parcels of material `m` that ended whole in a geometry cell took away: zero (no parcel loses mass) |
| `real(R8) function relaxation_time(igloo)` | in | the largest drag time of the parcels in flight, on the gas handed last (inside a step at their stage states, in the cells the next stage locates them in); 0 without parcels |
| `subroutine parcel_totals(igloo, m, mass, momentum, energy)` | in, in, out, out(3), out | the parcels in flight of material `m`: $\sum M$, $\sum M v$ (on a wedge each $M v$ turned to the meridian plane: axial, radial, azimuthal), $\sum M(h + \lvert v\rvert^2/2)$ on IGLOO's enthalpy datum, summed in slot order |
| `subroutine injected_totals(igloo, m, mass, momentum, energy, pending)` | in, in, out, out(3), out, out | what the inlet sites of material `m` released since the run's start (continued through a population file): $\sum M$, $\sum M v$ (on a wedge in the meridian plane, where the release points lie), $\sum M(h + \lvert v\rvert^2/2)$ at release; `pending` the mass the sites hold now [kg]; zero without sites |

The parent gives the run's simulation time once, after `setup` and `read_population` and before the first step:
`call set_time(igloo, t0)`. The parcels of a text population take it, a binary population brings its own (`set_time`
must then agree with it to $10^{-12}$), and `Shared_Step_End` advances the clock by the step: every live parcel's time
is `run_time(igloo)`, the same sum. `set_time` stops after a step has begun and on a negative time; without it the
clock starts at 0 or at the binary file's time.

With `[IGLOO-BC] parcels-per-cell` > 0 the inlet sites release at the start of a step
([Injection in a shared step](../theory/numerics/time/shared-step.md#injection)): `next_step` called between steps
rates the releases due and keeps them with the offer, `Shared_Step_Begin` makes them and then adds each site's mass
flow times the step to its pending mass, on the face's gas mass flow and velocity handed before `next_step`. An offer
made inside a step holds no release: the step given against it releases nothing and the mass waits for the next
offer between steps (an offer is made inside a step from `Shared_Step_Begin` to `Shared_Step_End`, before its first
stage too); `read_population` drops the releases of the offer. Per material and at every step's end,
`mass + pending` of `injected_totals` is the sum over the steps of each site's mass flow times the step, and the mass
of `parcel_totals` is the population's at the start of the first run of the chain plus `mass` less the mass that
left since.

One coupling step, the gas at $t^n$ handed:

```fortran
dt = min(dt_gas, next_step(igloo, n))
call give_step(igloo, dt, why)              ! why /= '': the step is refused
call Shared_Step_Begin(igloo, n)
do k = 1, n
  if (k > 1) call igloo%reset_state(external_gas=gas)   ! the gas of stage state k-1; the parcels are kept
  call Shared_Step_Stage(igloo, k)          ! igloo%source: what the parcels give the gas at this stage
  ! the gas's own stage k, gas_rate(igloo, b, i, j, k) added to its residual
  if (k == n) call Shared_Step_Events(igloo)
enddo
call Shared_Step_End(igloo)
```

In a time-accurate run `reset_state` re-imports the gas and drops the faces `set_ghost_face` provided, and keeps the
population; `solve` stops. A parent that owns the gas arrays takes the other route, hydra's coupler's: `setup` once,
never `reset_state`, the gas written into the interior cells of `igloo%gasblock` (the fields `import_gas` sets) before
`next_step` and before each stage $k > 1$. At `gas-order = 2` the offer at a step's start and each stage fill the
ghost ring from the interior; on
this route the faces `set_ghost_face` provided stay in force, with the values last given, until the parent gives
them again, since only `reset_state` drops them. Every routine is called outside a parallel region and opens its
own.

Under MPI the interface runs with an owner map (`set_block_owner`, [Block
mode](parallelization.md#block-mode)): every rank calls the routines in the same order; `next_step`,
`relaxation_time` and `parcel_totals` return the value over every rank, the same on every rank, and `next_step` and
`relaxation_time` are called between steps only. Each rank writes the gas of the blocks it owns, nothing else: at
`gas-order = 2` a ghost node whose value comes from another rank's block is computed on that rank and exchanged
inside `next_step` and `Shared_Step_Stage`. With injection sites, a site's releases are made by the owner of
its face cell's block; `injected_totals` returns the totals over every site, the same on every rank and in the same
order at every rank count; the release record is one file, the one-rank file byte for byte.

`give_step` refuses a step that `next_step` has not offered for this step (`next_step has not given the step IGLOO
can take`), one longer than the offer by more than $10^{-12}$ of it (`the step is longer than IGLOO can take
(next_step)`) and one that is not a positive finite number; an offer is void once its step has begun.
`Shared_Step_Begin` stops on a step `give_step` has not accepted, on a stage count other than the one `next_step`
was offered for, on a previous step not ended and on a run with an offer through `add_absorption_rate` or
`add_removal_rate` (the exchange channels of a steady run; `add_birth_rate` stops at the call); the stages must
come in order and `Shared_Step_Events` once, after the last, and a stage, the events or the end of a step not begun
stop. The offer stops on a parcel's cell
whose gas is not finite or not above 0 K and, under a drag law that depends on the Mach number (Carlson-Hoglund,
Henderson, Crowe, Hermsen), on a parcel whose slip Mach number exceeds 10, the end of the drag factor's table
(`IGLOO: time-accurate offer: a parcel's slip Mach number ... exceeds 10.0, the end of the step bound's drag factor
table of <law>`) and, under Henderson, on a parcel above $T_p/T_g = 1000$, the end of its last tier (`IGLOO:
time-accurate offer: a parcel's Tp/Tg ... exceeds 1000.0, the end of the step bound's drag factor tables of
Henderson`); the first offer that takes Henderson's tier up to $T_p/T_g$ 100 or 1000 prints `[IGLOO] time-accurate: a
parcel's Tp/Tg is ...: the step bound takes Henderson's drag factor table up to Tp/Tg ...`. After each stage
`igloo%source` holds that stage's rates on the geometry cells (deposited with the volume partition, not mollified),
which `gas_rate` returns; each stage allocates them anew. The deposits are atomic updates of shared arrays: one
thread repeats them bit for bit, more threads can change the last bits of a cell's sum from run to run.

The outputs of a time-accurate run, at the parent's clock: after the last `set_output(.true., tag)` (or none),
`writeout` writes the last stage's source, the snapshot of the parcels in flight and, with `[IGLOO-Erosion]`, the wall
file of the impacts since the previous `writeout` over the sum of the steps since then
([The wall file](../user/configure/erosion.md#the-wall-file)), every name tagged with `tag` (`''` before any call);
after `set_output(.false., tag)` it writes nothing and the wall window goes on. A `writeout` inside a step (after
`Shared_Step_Begin`, before `Shared_Step_End`) stops: `IGLOO: writeout: inside a time-accurate step (Shared_Step_End
first)`. hydra-MI2 calls `set_output(.true., tag)` and `writeout` at each common write and at the end of the run, the
tag `''` with MOSE's `sol-overwrite = true` and on the run's last write, else `-` and MOSE's output number. When an
output and `write_population` fall on the same step, `writeout` comes first: the population file holds the open wall
window, and one written after `writeout` holds the empty one that follows (the other order would count the window
again after a restart).

```fortran
call igloo%set_output(.true., tag)
call igloo%writeout()
call write_population(igloo, path, run_time(igloo))   ! when the restart field is written at this step
```

The exit records of a time-accurate run, `OUTPUT/<prefix>outloc-<material>.dat` (`.bin` with `particle-format =
binary`), are written at each step's events: the columns of the steady exit row with `M`, the parcel's mass, and
`time`, the simulation time of the step's end. A new run replaces the file at its first step; a run continued with
`read_population` (a binary file read before its first step) appends to it (a binary file keeps its one header),
once cut back to what it held when the population file was written ([A continued run's
records](#a-continued-runs-records)). At its first step, before it changes any file, the continued run checks
the file it appends to begins with this run's header, the whole of it: the material, the column names and, in a
binary file, the stream, groups, layout and zone; another stops the run: `IGLOO: <file> holds no exit records of this
run's columns: a continued run appends to it`. It also stops when the file of the other particle format holds this
run's exit records (a continuation in another format would leave them there), also when the record is to begin
anew: `IGLOO: <other> holds exit records of this run in the other particle-format: a continued run appends to <file>
(continue in that format, or move <other> aside)`. So a format can change only at a new run, or once the other
format's file is moved aside. A parcel
whose end-of-step position no cell holds
ends there with bc 0, and the events warn once for the step: ` [WARNING] step <n>: <k> parcel(s) whose end position
no cell holds: ended, bc 0 in the exit records`. A binary population file named by
`[IGLOO-Parameters] population` starts a new run (its records are replaced). `write_population` writes exactly `path`: a
coupler that needs an atomic file writes `<file>.part` and renames it. The file is written in the machine's native
byte order and carries no marker of it: it is read back on a machine of the same order (on another, its layout
version reads as a different number and the file is refused). `write_population` writes version 4 (below); IGLOO
reads the versions of earlier releases too: version 1, version 2 (with `[IGLOO-Erosion]`: the same with the version
field 2 and the wall window after the slots) and version 3. The binary layout of version 1 (stream access):

| Field | Type |
| :--- | :--- |
| `IGLOOPOP` | 8 characters |
| version, time [s], number of materials | int32, real64, int32 |
| per material: name length, name, number of groups | int32, characters, int32 |
| per group: last ID given, number of slots | int32, int32 |
| per slot (free slots too, in slot order): ID, block and cell, RNG state; time, $N$, $M$, $m$, $d$, the conserved state $(x, Mv, M(h + \lvert v\rvert^2/2))$ | int32, 4 × int32, int64; 12 × real64 |

A free slot has a negative time; a live slot's time is the run's clock (`run_time`). A live slot's $N$, $M$, $m$ and
$d$ are positive and finite: the reader refuses a file with one that is not.

The wall window of version 2, after the last slot:

| Field | Type |
| :--- | :--- |
| `IGLOOWIN` | 8 characters |
| the open window's duration (the sum of its steps), the last closed one's [s], the number of wall faces | real64, real64, int32 |
| per wall face (by block, faces 1 to 6): block, face, the shape of its sums (2, materials, $N_m$, $N_n$) | int32, int32, 4 × int32 |
| then its sums of the open window and of the last closed one: per cell and material the eroded mass $\sum ME$ and the mass $\sum M$ [kg] | real64 each, column-major |

Read by `read_population` with `[IGLOO-Erosion]`, a file with a wall window (version 2, or 4 with its bit 2) gives
back both windows (its wall faces must be the run's, each once and of the run's shape; the file is refused
otherwise, the run's window untouched); a file without one, or a text file, opens an empty window (an open one is
dropped) and says so: ` [IGLOO] time-accurate: <file> holds no wall window: the wall window opens empty here`. A file
with a window read without `[IGLOO-Erosion]`, or named by `[IGLOO-Parameters] population`, starts no window: its
window is read past,
` [IGLOO] the population file <file> holds a wall window: read past (a new run, or a run without [IGLOO-Erosion])`.

Version 4: after the number of materials an int32, the sections word, says which sections follow the slots (1: the
injection section, with injection sites; + 2: the wall window, with `[IGLOO-Erosion]`; + 4: the records, always
written), a group's last ID given is an int64, and each slot's ID is an int64 and the slot ends with its birth
record, the block and cell and the face of the site that released it (5 × int32; 0 for a parcel of a population
file): 148 bytes a slot. After the last slot come the injection section (with sites), then the wall window (with
`[IGLOO-Erosion]`), then the records:

| Field | Type |
| :--- | :--- |
| `IGLOOINJ` | 8 characters |
| per material: the released mass [kg], momentum [kg m/s] and energy [J] | real64, 3 × real64, real64 |
| per group: the ID base of its sites, the number of sites | int64, int32 |
| per site, in site order: its face cell (block, face, m, n), its pending mass [kg], the clock of its last release [s], its releases | 4 × int32, real64, real64, int32 |

The $k$-th release ($k$ from 0) of site $s$ of a group of $S$ sites takes the ID base $+ s + Sk$; the base is the
group's last ID given when its sites started (0 without a population file).

Read by `read_population` or as `[IGLOO-Parameters] population`, a file with sites gives back the birth records, the
site state, the ID bases and the released totals (`injected_totals` counts from the first run of the chain); its
sites must be the run's, group by group, count and face cells: `IGLOO: the population file <file>: material <mat>
group <g> holds <k> injection sites, the run <n>`, also from a run without sites, or `..., <k> injection sites in the
file and <n> in the run: site <s> is face cell (b,f,m,n) in the file, (b,f,m,n) in the run`. Each site's pending mass
must be finite and $\ge 0$, its last release finite and its releases $\ge 0$, each material's released totals finite:
`IGLOO: the population file <file>: material <mat> group <g>, injection site <s> (face cell (b,f,m,n)) has a pending
mass that is not finite and >= 0: <value> kg` (`has a last release time that is not finite: <value> s`, `has a
negative release count: <n>`), `IGLOO: the population file <file>: material <mat> has a released total that is not
finite: mass <value> kg, momentum (<x>, <y>, <z>) kg m/s, energy <value> J`. A group's ID base must be $\ge 0$ and at
most its last ID given: `IGLOO: the population file <file>: material <mat> group <g> has a negative ID base: <b>`
(`has the ID base <b>, above its largest ID given, <l>`); and no parcel of the file may hold an ID its sites would
give again, an ID above the base $b$ whose count $\lfloor (ID - b - 1)/S \rfloor$ is not below the release count of
its site $((ID - b - 1) \bmod S) + 1$: `IGLOO: the population file <file>: material <mat> group <g>: parcel <id>
holds an ID that injection site <s> gives again from its release count <n> (ID base <b>)`. In every version no parcel
in flight may hold an ID above its group's last ID given: `IGLOO: the population file <file>: parcel <id> of <mat>
holds an ID above its group's largest ID given, <l>`. The sites, the totals and the file's ID bases are set only from
a file read whole: a refused file leaves the sites and totals as the read's start leaves them, nothing pending,
nothing released, the last release at the file's time, and each group's ID base at its last ID given as the read
leaves it (the parcels it held up to the refusal are in place, as for every refused file, none above that ID, so the
sites number on above them). Version 3 (int32 IDs and last IDs, the
window flag after `IGLOOINJ`, no ID base) is read as well: a group's base is its last ID given, its sites' counts as
stored. A version-1 or -2 file, a version-4 file without sites, or a text file, read by a run with sites starts them
with nothing pending, nothing released, the base at the group's last ID given and their last release at the file's
time (a text file's: the run's clock).

The record section, last:

| Field | Type |
| :--- | :--- |
| `IGLOOREC` | 8 characters |
| per material: the length [bytes] and the check of its exit record, then of its release record | 4 × int64 |

A length of −1 says the run had not written that record at the save, −2 that the save could not take its length
(the check 0 in both). A record the run does not write (a material without injection sites, or `[IGLOO-IO]
out-injection = off`) keeps what the save it continued from recorded, its file neither read nor changed: the length
and check read, −1, or −2 (also when that file had no record section); a new run saves −1 for it. A file whose
sections word holds another bit is refused (`IGLOO: the population file <file> holds the sections word <n>: bits
other than 1 (sites), 2 (wall window) and 4 (records) are unknown`), and so is one
whose record section is not where the word puts it (`... holds no records where its sections word puts them`), ends
early (`... ends before its last record`), holds a length below −2 (`IGLOO: the population file <file>: material
<mat> has a record length below -2: <n>`) or is followed by more bytes (`... holds bytes past its records`). IGLOO
2.5 and older do not read a file with the record section: they know bits 1 and 2 only.

For a foreign reader: every file `write_population` writes is version 4, also without sites and with every ID below
2147483648: `IGLOOPOP`, the version 4 (int32), the time (real64), the number of materials (int32), the sections word
(int32, bytes 25-28 of the file); per material its name length, name and group count; per group the last ID given as
an int64, then the slot count (int32); per slot the ID (int64), block and cell (4 × int32), RNG state (int64), the 12
real64 of version 1 and the birth record (5 × int32, zero for a parcel read from a population file), 148 bytes. The
sections word is 4 (the records alone), 5 (sites and records), 6 (wall window and records) or 7 (all three); after
the slots come the injection section (bit 1), the wall window (bit 2) and the record section (bit 4), in this order:
the record section is the file's last 8 + 32 × (number of materials) bytes. A reader that stops after the slots, or
after the wall window, reads such a file as it read version 4 with the same sections.

### The records of a step

The exit and the release records are written in place, a step's rows at a time (in block mode the root merges the
ranks' parts of the step into the file). Each record stands alone: a step whose rows of one record cannot be written
(a full disk, a quota, a part of a rank that failed) warns ` [WARNING] <file> was not written (status <n>)` and drops
that record's rows of the step whole, not the other record's:

- an append whose open fails, and a rank's part that fails (block mode), reach no byte of the record: nothing is cut,
  and that warning is the only one;
- a record the step appends to, when the failure reached its bytes, is cut back in place to the bytes it held before
  the step (POSIX `truncate`), with a second warning, ` [WARNING] <file>: the step's rows dropped, the record cut back
  to the <n> bytes it held before the step`: the record holds the whole rows of the earlier steps, and a later step
  that fits appends after them;
- the step that begins the record leaves none of its bytes, with a second warning that says how and ends `: the next
  step that writes the record begins it`: a regular file it wrote is removed (`the file removed`), or emptied when its
  directory refuses the removal (`the file emptied (kept at its path)`); a symbolic link, a pipe or a device at the
  path, which is written in place, is kept: a link to a file has its target cut to zero bytes (`the file emptied (kept
  at its path)`), a pipe or a device holds nothing and cannot be emptied (`the file kept at its path, not emptied
  (status <n>)`); a file neither removed nor emptied: `the file could neither be removed nor emptied (status <n>)`. In
  block mode with `[IGLOO-IO] atomic-output = true` or `nosync` and a regular file or none at the path, the merged
  file is written under its temporary name, and when it fails the previous file stays (`false` writes it in place). A
  file the step could not open is left as it was. The record stays to begin, and a save before the next step that
  writes it records no record of the run (−1). A file left empty at the path (a link's target, or a file whose removal
  was refused) stops, before any change, a run continued from a binary population file that does not record that
  record as absent (one saved before the failure, one that records its length as unknown, one without the record
  section): `IGLOO: <file> holds no exit records of this run's columns: a continued run appends to it` (`release` for
  the release record); delete the empty file (for a link, its target: the record is then begun through the link) and
  the continued run begins the record anew;
- a cut-back that fails (`truncate` refuses the file: a device) warns once, ` [WARNING] <file>: the step's rows could
  not be cut off (status <n>): the record's length is unknown to the saves of this run`, and every later save
  records the length unknown (−2) whatever the file then holds, until the record is begun anew; the later steps
  append to it.

In block mode the root writes, cuts, removes and empties, and every rank takes its status and outcome.

### A continued run's records

At each save, between two steps (`write_population` inside a step stops: `IGLOO: write_population: inside a
time-accurate step (Shared_Step_End first)`), the population file records per material the length of its exit
record and of its release record (the file's end after the rows of the steps up to the save; in block mode the
merged file the root writes) and a check of their last bytes: the CRC-64 of the last $\min(L, 4096)$ of the first
$L$ bytes (the polynomial of ECMA-182, reflected, `0xC96C5795D7870F42`, the initial value and final xor all ones, as
xz's: the check of `123456789` is `0x995DC9BBDF1939FA`). The rows of the next step, its releases too, come after
them. What a save records of each record:

- a record the run has opened since the population file it continued from was read (every record of a new run once
  its first step has written it): its file as it stands, with `[IGLOO-IO] atomic-output = true` forced to the disk
  (fsync) first, so that a population file that reached the disk never describes rows that did not (IGLOO does not
  sync the population file itself; with `nosync` or `false` nothing is synced); a file whose end is not a row's end
  (binary: not its header and whole rows; text: no line feed at its end), or that cannot be read or forced to the
  disk, and a record with a step's failed write that could not be cut off ([The records of a
  step](#the-records-of-a-step)): −2, unknown, with one warning, ` [WARNING] <file>: its length at the save is
  unknown (<reason>): <path> records none of it, and a run continued from it appends to the record as it stands`
  (as to a record of a population file without the record section); no file at its path: −1 (a continuation then
  begins it anew). The run's own failed writes leave whole rows (each is cut back at its step), so an end off a row
  is a write the run did not see fail (a killed run) or a cut made outside it, and the save sees it at the record's
  end only: when rows follow such a cut, a binary record is off its row grid unless the bytes cut add up to whole
  rows, and a text record ends with a line feed (its size recorded, the cut row glued to the next);
- every other record, no file looked at: what the population file read gave (the length and check read, −1 or −2;
  −2 for every record of a file without the record section), at a save before the first step of a continued run
  and at every save of a record the run does not write; −1 when the run read no population file.

A save never fails for a record's sake.

A run continued from such a file (`read_population` before its first step) settles every record it writes (the exit
record of each material; the release record of each material with injection sites, unless `[IGLOO-IO]
out-injection = off`) at its first step, before that step writes anything: first each record's verdict, materials
in order, the exit record before the release record, after the header checks above; then, when no record is
refused, the changes:

- the length recorded and the check equal: appended to as it stands, the file not rewritten;
- longer, the length recorded at the end of a row (a binary file: its header and whole rows; a text file: at least
  its header lines, and a line feed at that byte) and the check of its first $L$ bytes equal: cut to $L$ in place
  (POSIX `truncate`: the file keeps its inode and mode, a symbolic link is followed, no room is needed), forced to the
  disk with `atomic-output = true`, one notice, ` [IGLOO] <file>: <n> rows after the restart state dropped (<b>
  bytes)`, then appended to: the rows the first run wrote after its save are written once, those of the
  continuation;
- no record at the save (length −1): begun anew, a file at its path replaced with one notice, ` [IGLOO] <file>: the
  population file records no row of it at the save: begun anew, the file there replaced`; no file at its path:
  begun;
- the length unknown (−2): appended to as it stands, with the warning of a population file without the record
  section (below);
- shorter than recorded, a length that does not end a row of it, or another check: the run stops, `IGLOO: <file> holds
  <n> bytes, fewer than the <L> the population file recorded at the save (rows that never reached the disk, or
  another run's file): the record and the population file do not belong together (move <file> aside under a name not
  yet used: the continued run then begins it anew)` (`IGLOO: <file>: the length the population file recorded at the
  save, <L> bytes, does not end a row of it: ...`, `IGLOO: <file>: its first <L> bytes are not those the population
  file checked at the save: ...`);
- a file it cannot read, or a record to cut or whose header is to be widened (an IGLOO 2.3 binary record) it cannot
  open for writing (each is opened once, nothing written): the run stops, `IGLOO: <file> cannot be read (status <n>):
  a continued run checks it against the population file (make it readable, or move it aside under a name not yet
  used: the continued run then begins it anew)`, `IGLOO: <file> cannot be written (status <n>): it is to be cut to
  the <L> bytes the population file recorded at the save (make it writable, or move it aside under a name not yet
  used: ...)`, `IGLOO: <file> cannot be written (status <n>): its header is to take this run's ID width, I20 (...)`.

A refusal stops the run before any file is changed: every record of every material keeps its bytes, modification
time and inode. After the remedy the record begun anew holds the rows the continuation writes, those after the save;
the earlier rows are in the file moved aside (a name already used would lose the file there). A `truncate` that fails
all the same (the file changed after its check) stops the run, `IGLOO: <file> could not be cut to the <L> bytes the
population file recorded at the save (status <n>): the record is as it was`; the records settled before it in the
order above may be cut already, and a second continuation from the same file finds them at their lengths. A cut
whose sync fails is made all the same and warns, as an output whose sync fails at its commit does, and the run goes
on: ` [WARNING] <file> was cut to the <L> bytes the population file recorded at the save, but could not be forced to
the disk (status <n>)`. In block mode the root reads, checks and cuts the merged
files, and every rank takes the verdicts and stops alike. A population file without the record section (IGLOO 2.5
and older) cuts nothing: its records are appended to as they stand, with one warning per record file, ` [WARNING]
<file>: the population file read records no length of it: appended to as it stands, so its rows after the restart
state, if any, stay in it twice (a population file written by this IGLOO is cut exactly)`. A text population file,
or a binary one read inside a run (after a step), leaves the run's records as they are; a refused read leaves none of
them to settle.

# Numerics

The keys are in `[IGLOO-Numerics]`. Those of the integrator and of the reflections have their own pages:

| For | Page |
|---|---|
| `ode-solver`, the tolerances and the limits of the integration | [Integrator & Tolerances](../advanced/integrator.md) |
| `graze-standoff`, `corner-clear`, `max-reflections` | [Grazing Reflections](../advanced/reflections.md) |
| `mdot-max` | [Parcel Injection](injection.md#on-the-inlet-faces) |

## The gas at a parcel

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `gas-order` | `2` | how the gas is sampled at a parcel: `1` the value of the cell's centre, `2` a second-order reconstruction ([Gas-state interpolation](../../theory/numerics/gas-interpolation.md)) |

With `gas-order = 2` the gas near a boundary also depends on the code of the face
([The gas ghost ring](../reference/connected-faces.md#the-gas-ghost-ring)).

## Smoothing the fields

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `mollify` | `on` | smooth the source and Eulerian fields before writing them ([Mollification](../../theory/numerics/fields/mollification.md)) |
| `mollify-passes` | `8` | the number of smoothing passes; the filter width is about $\sqrt{n/2}$ cells. `0` turns smoothing off |

## Time-accurate runs

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `time-accurate` | `false` | `true`: the parcels persist and advance with a gas solver in physical time, one shared step at a time, through a coupler's calls ([The step interface](../../development/coupling.md#the-step-interface)); `bin/IGLOO` then stops at `solve` |
| `step-tolerance` | `1e-3` | $\varepsilon > 0$ of the step bound ([A Shared Step](../../theory/numerics/time/shared-step.md#the-step-bound)); $r_1$ is at most 0.1, 0.447, 0.463 for 1, 2, 3 stages (one step keeps the parcel enthalpy within 1 % of the slip kinetic energy; a notice when the cap binds) |

The parcels of the first step come from `[IGLOO-Parameters] population`, a file named relative to the case directory;
without the key the run starts empty, and a steady run refuses the key. The file is text or a binary population file,
told apart by its first bytes. The text form starts with one of two header lines:

```text
material x y z u v w T d N
A 0.07375 0.025 0.025 1.0 0.0 0.0 600.0 2.0e-5 100.0
```

```text
material group x y z u v w T d N
A 1 0.07375 0.025 0.025 1.0 0.0 0.0 600.0 2.0e-5 100.0
```

one parcel a line, tokens separated by blanks (no `,` or `/`), SI units: the position, the velocity, the temperature,
the diameter and $N$, the number of particles of the parcel ($T$, $d$ and $N$ positive). `material` is a material
name of the phase file. `group` is the material's group, 1 to the count its line of the phase file gives (a group is
one injection family); without the column every parcel joins group 1, and a material of several groups gets one
notice: ` [IGLOO] <n> parcels of <material> read without a group: assigned to group 1 of <count>`. A parcel must lie
inside the domain. The binary population file is what the step interface writes (`write_population`): every slot of
every group with its conserved state, each parcel in flight in a cell of the mesh it was written on (a file of another
mesh is refused). Named here, it starts a new run from those parcels: the exit records are replaced at the first step
and the run's clock starts at the file's time, which its parcels carry (` [IGLOO] time-accurate: population read from
<file> (binary): a new run from its parcels at its time, its exit records replaced (read_population continues a
run)`). The parcels of a text file take the run's clock: 0, or the simulation time the parent gives (`set_time`). A
parent continues a run with `read_population` ([The step interface](../../development/coupling.md#the-step-interface)),
which cuts the exit and release records back to the population file's save, then appends to them: the rows a run
wrote after its save are written once, by the continuation.

A time-accurate run takes drag and heat only (no evaporation, burning, solidification or breakup), writes the source
only (`[IGLOO-IO] out-file` absent means `S`) and does not mollify it. It refuses at set-up:

- `[IGLOO-IO] out-file = E`, `E+S` or `ALL`;
- `[IGLOO-Physics] body-accel`, `[IGLOO-Parameters] probe-ids` and `time-end`;
- more than one MPI rank without an owner map (`set_block_owner`): ` IGLOO: [IGLOO-Numerics] time-accurate = true runs
  on one MPI rank, or on several with an owner map (set_block_owner)`;
- chimera faces (102).

A coupler's `add_birth_rate` stops in a time-accurate run: births join the steady sweep (`solve`), which such a run
never takes ([Born as new parcels](../../development/coupling.md#born-as-new-parcels)).

On an axisymmetric wedge mesh a step may carry a parcel through any number of sectors: a stage's state and the end of
the step are turned back into the sector about the axis ([Axisymmetry](../boundaries/symmetry-walls.md#axisymmetry-200)).

### Injection at the inlet faces

A boundary file that holds inlet cells (codes 401–403, 411 and 413, whatever their loading) needs
`[IGLOO-BC] parcels-per-cell`, an integer $N$ from 0 to 999999999; without it the set-up stops: `IGLOO:
[IGLOO-Numerics] time-accurate = true with inlet faces needs [IGLOO-BC] parcels-per-cell (0 = no injection)`, and a
value that is not an integer from 0 to 999999999 (at most 9 digits) stops the reading of `input.ini`: `IGLOO:
[IGLOO-BC] parcels-per-cell must be an integer from 0 to 999999999` (`-`, the registry's default, is the key not set).
A steady run ignores the key, with a notice.

With $N = 0$ the inlets inject nothing: the parcels come from the population file only. With $N > 0$ the set-up pins
the inlet faces as a steady run does (`ds`, `ds-degen`, `fsample` and `mdot-max` shape the points, a cell of loading
zero for a family pins none) and keeps the points as injection sites, one per boundary face cell and group, in the
pinning order: ` IGLOO: time-accurate injection: <n> sites, <p> points, parcels-per-cell = <N>`. A boundary file
with a code 404–410, 412, 414–420, 501 or 502 is then refused (the pinning would read an inlet payload those cells
do not carry), and so is a site of the Dirac law whose radius, field 6, is not positive (a law whose spread, field
7, is not positive reads as the Dirac law): `IGLOO: time-accurate injection: face cell (b,f,m,n), family <f>: its
size law gives no positive diameter (field 6, the radius, is <r>)`. Parcel IDs are 64-bit integers. The $k$-th
release ($k$ from 0) of the $s$-th of a group's $S$ sites takes the ID $b + s + Sk$, $b$ the group's largest ID
when its sites started (0 without a population file): a site's IDs follow its own releases, the same at every rank
count. The offer that would number a release past 9223372036854775807 stops the run, `IGLOO: time-accurate
injection: material <mat> group <g> has released parcel IDs up to the largest one, 9223372036854775807 (parcel IDs
are 64-bit integers)`.

At the start of each step a site releases one parcel when it has mass pending, at most $N$ of its own parcels (born
at that site) are still in its injection cell, the parcel's velocity points into the domain, and $\tau/(N+1)$ has
passed since its last release (since the run's start for the first), $\tau = \ell/\lvert v\rvert$ the chord $\ell$
of the injection cell ahead of the point along the release velocity over the speed (on a mesh of one cell layer the
chord against the four lateral faces, along the velocity's in-plane part, measured along the velocity to that face's
plane). The parcel takes the whole
pending mass $M$, the site's next point (the points in turn), the velocity and the temperature the inlet's columns
give a steady injection, and a diameter drawn by the inlet's size law from its own random stream; its number of
particles is $M/m$. Then the pending mass of every site grows by the site's mass flow (the steady rate of its
points) times the step ([Injection in a shared step](../../theory/numerics/time/shared-step.md#injection)).

Its files: the exit records, one file per material for the whole run (`outloc-<mat>.dat`, `.bin` with
`particle-format = binary`), written at each step's events; with $N > 0$ the release records (`injection-<mat>.dat`
or `.bin`, [Files of a time-accurate run](../reference/output-files.md#files-of-a-time-accurate-run)), written at
each step's start; and at each output the coupler asks for (`writeout`) the
last stage's source, the snapshot of the parcels in flight (`snapshot-<mat>.dat` or `.bin`) and, with
`[IGLOO-Erosion]`, the wall file as rates averaged over the time since the previous output
([The wall file](erosion.md#the-wall-file)). The names of an output carry the coupler's tag
([The step interface](../../development/coupling.md#the-step-interface)).

The keys of the steady sweep that a time-accurate run reads and ignores are named in one notice at set-up, those of
the list that `input.ini` sets: ` [IGLOO] time-accurate: keys of the steady sweep, without effect here:
[IGLOO-Numerics] ode-solver relative-tol absolute-tol [IGLOO-BC] ds`. The list: `[IGLOO-Numerics]` `ode-solver`,
`max-steps-ode`, `relative-tol`, `absolute-tol`, `fail-after`, `max-inner-iter`, `mass-tol`, `mdot-max`,
`max-reflections`, `mollify`, `mollify-passes`; `[IGLOO-IO]` `out-traj`, `out-scatter`, `out-injection`, `out-time`,
`traj-variables`, `print-dcell`, `print-dtime`, `print-ds`, `fsample-traj`, `scatter-floor`, `stokes-length`,
`plane-x`; every key of `[IGLOO-BC]` but `parcels-per-cell`. With `parcels-per-cell` > 0 the list drops `ds`,
`ds-degen`, `fsample` and `mdot-max`, which then shape the injection points, and `out-injection`, which then
switches the release records.

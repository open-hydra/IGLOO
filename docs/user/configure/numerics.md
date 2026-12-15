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
which appends to the exit records.

A time-accurate run takes drag and heat only (no evaporation, burning, solidification or breakup), writes the source
only (`[IGLOO-IO] out-file` absent means `S`) and does not mollify it. It refuses at set-up:

- `[IGLOO-IO] out-file = E`, `E+S` or `ALL`;
- `[IGLOO-Physics] body-accel`, `[IGLOO-Parameters] probe-ids` and `time-end`;
- more than one MPI rank, chimera faces (102) and an axisymmetric wedge mesh.

Its files: the exit records, one file per material for the whole run (`outloc-<mat>.dat`, `.bin` with
`particle-format = binary`), written at each step's events; and at each output the coupler asks for (`writeout`) the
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
`plane-x`; every key of `[IGLOO-BC]`.

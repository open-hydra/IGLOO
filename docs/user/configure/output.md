# Output

What IGLOO writes in `OUTPUT/`, and how often. The keys are in `[IGLOO-IO]`. What each file holds, column by column, is
in [Output Files](../reference/output-files.md).

## Which files

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `out-file` | `E+S` | which fields: `E` the Eulerian fields of the particles, `S` the source fields of the gas, `E+S` both (also `S+E`, `ES`, `SE`, `ALL`, `both`, any case). Another word stops the run |
| `out-traj` | `on` | the trajectory files |
| `out-scatter` | `on` | the scatter cloud |
| `out-injection` | `on` | the injection records, `injection-<mat>.dat`: the state of every injected parcel as it enters ([Injection records](../reference/output-files.md#injection-records)) |
| `traj-variables` | `mech thermo` | the column groups of the trajectory, scatter and snapshot rows, any of `mech`, `thermo`, `adim`; `all` for the three, `none` for none ([Row variables](#row-variables)). Another word stops the run |
| `stokes-length` | — | the length $L$ [m] of the Stokes number of `adim`; absent or ≤ 0: the shortest edge of the parcel's cell |
| `out-time` | `off` | `on` adds the parcel's time [s], after the column `ID`, to every trajectory and exit row |
| `plane-x` | — | planes normal to $x$ at the listed positions [m], e.g. `plane-x = 0.001 0.18`: one record per crossing in `planes-<mat>.dat` ([Plane crossings](../reference/output-files.md#plane-crossings)). An empty value or a word that is not a number stops the run |
| `timers` | `off` | `on` prints the wall time of each phase, the parcel counts and the load balance after each write ([Parallelization](../../development/parallelization.md#per-phase-timers)) |
| `particle-format` | `ascii` | `ascii`: the particle files are Tecplot text, `<kind>-<mat>.dat`; `binary`: `<kind>-<mat>.bin`, a header and rows of one fixed size ([Binary particle files](../reference/output-files.md#binary-particle-files)). Another word stops the run |
| `field-format` | `ascii` | `ascii`: the grid files are `.tec`; `szplt`: `.szplt`, Tecplot's binary format, through ORION's TecIO writer. A build without TecIO stops the run on `szplt`, as on another word; inside hydra, TecIO comes with `figaro build ... --use-tecio` |
| `atomic-output` | `true` | how each file takes the place of the previous one ([How the files are written](#how-the-files-are-written)): `true`, `nosync` or `false`. Another word stops the run |

The exit records (`outloc-<mat>.dat`, `.bin`) are written by every sweep that writes its files.

Inside hydra-MI2 hydra's `[HYDRA-IO]` keys decide which sweeps write; IGLOO has no key for it ([Coupling with other solvers](../../development/coupling.md#which-sweeps-write)).

## How the files are written

A grid file, a particle file of a sweep and a snapshot are each written under a temporary name, `<name>.part.<ext>`
(`source.part.tec`, `trajectories-A.part.dat`), and renamed over `<name>.<ext>` once whole: a copy or a reader taken
during the write, a run killed during it or a full disk meet the previous complete file, never one in part.
`atomic-output` chooses how:

| Value | The file | Room on the disk |
| :--- | :--- | :--- |
| `true` | written under the temporary name, forced to the disk, renamed: after a crash of the machine too the file is the previous or the new one | the previous file and the new one, for the time of the write |
| `nosync` | the same without forcing the file to the disk: as safe against a killed run, while a crash of the machine before the system has written the data to the disk may leave a short file | as `true` |
| `false` | written in place, as by IGLOO before this key: a write that stops leaves the file cut | one copy |

Inside a coupler the default is the coupler's (hydra's `[HYDRA-IO] atomic-output`); the key in `[IGLOO-IO]` takes
precedence. The run's log says which value is in force (`>> Output files: atomic-output = ...`).

A file that cannot be written (a full disk, a quota, a permission) is a warning, `[WARNING] <file> was not written
(status N)`, and the run goes on; the previous file stays as it was (with `false` the file is cut). A run-time library
may lose the failure of the last write of its buffer (gfortran's, at a full disk or a quota, returns no error on the
write, the flush or the close): IGLOO compares the size of each file on the disk after its close with the size
written, and a file shorter than that is such a failure (status 9001; 2 for a grid file). A file written by ORION's
writer (the wall file, the `szplt` files, the grid files under `IGLOO_TEC_FAST=0` or that the stream writer declines)
has the check from the first ORION release after 2.3.0. Under MPI each rank writes its own part of a particle file
before the merge: when one rank's part fails, no rank's part stays and the merged file keeps the previous sweep's;
when the merged file fails, the ranks' parts stay beside it. A time-accurate run under an owner map (block mode)
merges its snapshots the same way, and the records of a step (`outloc-<mat>`, `injection-<mat>`) at the step that
begins them; the later steps append to the records in place. When a rank's part of a step fails, the step's rows of
every rank are dropped with the root's warning. A step whose rows of a record cannot be written drops that record's
rows of the step whole (each record stands alone): a record it appends to, when the failure reached its bytes, is cut
back to the bytes it held before the step (one more warning; an append whose open fails, or a rank's part that fails,
reaches no byte of it and has the one warning); a file it began is removed, or emptied and kept when its directory
refuses the removal or when it is a symbolic link to a file (the target emptied), and a pipe or a device at the path
is kept as it is (one more warning); so the record holds whole rows only and a later step that fits appends after
them. A record a time-accurate run could not begin (its file not opened or removed; under an owner map, a part, the
merged file or its renaming failed) is begun again at the next step that writes it, never appended to the previous
run's file. A cut-back that fails (the record a device) is one more warning, and the population files written after it
record that record's length as unknown.

A killed run leaves the temporary file of the write it was doing; the next run removes the temporary files of
IGLOO's outputs at its start (a line in the log counts them), and a run that ends normally at its end. Under MPI a
killed run, or a merge that failed, can also leave whole per-rank parts, `<name>.rank<r>.<ext>`: they are not
removed (they may hold the only copy of their rows); a later run that writes the same names replaces them, and the
others stay until deleted by hand. The records a time-accurate run appends to at every step (`outloc-<mat>`, `injection-<mat>`) are
appended in place: a run killed during a step leaves the rows written up to the kill, the last one possibly cut.

## Row variables

`traj-variables` chooses what a row of `trajectories-<mat>.dat`, `scatter-<mat>.dat` and `snapshot-<mat>.dat` holds,
by groups, the way `wall-variables` does for MOSE's wall file. Every row holds `X Y Z`, the diameter `d_p`, the particle mass `m_p`
and the `ID`. The groups add their columns in this order, whatever the order of the words:

```ini
[IGLOO-IO]
traj-variables = mech thermo adim
```

| Group | Columns | Where |
| :--- | :--- | :--- |
| `mech` | `U V W`, the velocity [m/s] | after `X Y Z` |
| `thermo` | `T`, the temperature [K]; `T_s`, the surface temperature of a `P2T` material | `T` before `d_p`; `T_s` after the time and `f` |
| `adim` | `St`, `Re_p`, `Ma_p`; `Nu` with `thermo`; `We`, `Oh` for a material that breaks up | at the end of the row (before the scatter cloud's `weight`) |

The default, `mech thermo`, is the row described in [Output Files](../reference/output-files.md#the-rows). The numbers
of `adim` take the gas where the parcel is, $s = |\mathbf u_g - \mathbf u_p|$ the slip:

| Column | Number | Written |
| :--- | :--- | :--- |
| `St` | Stokes, $\rho_p d^2 |\mathbf u_g|/(18 \mu_g L)$, $L$ = `stokes-length` or the shortest edge of the parcel's cell | always |
| `Re_p` | Reynolds, $\rho_g s d/\mu_g$ | always |
| `Ma_p` | Mach, $s/\sqrt{\gamma R T_g}$ | always |
| `Nu` | Nusselt, of the heat-transfer law in force (0 with `NoHeat`) | with `thermo` |
| `We` | Weber, $\rho_g s^2 d/\sigma$ | a material with a breakup model |
| `Oh` | Ohnesorge, $\mu_p/\sqrt{\rho_p \sigma d}$ | a material with a breakup model |

The exit, plane and injection records keep their columns.

## Trajectory rows

A trajectory row is written at the end of an integration segment. Three keys choose which segment ends get one:

| Key | Default | A row when |
| :--- | :---: | :--- |
| `print-dcell` | off | every `print-dcell`-th cell crossing, at `time-end` and at a boundary exit; it disables `print-ds` |
| `print-ds` | off | the parcel is this far [m] from its last row; ignored with `print-dcell` |
| `print-dtime` | off | this much time [s] has passed since the last row; ignored with `print-ds` |

- With `print-dcell` set, `print-dtime` still adds rows: at the first segment end on or after a target time
  that starts one `print-dtime` after the parcel's start and moves on by `print-dtime` at every row written.
- Rows fall on segment ends, which are cell faces: a `print-ds` equal to the cell size is decided by each step's
  overshoot ([Trajectories](../reference/output-files.md#trajectories)).
- A value of 0 or less turns `print-ds` and `print-dtime` off. A `print-dcell` below 1, or any of the three that is
  not a number, stops the run.

!!! note "A limit equal to the cell size"
    A row is written at the first segment end that reaches the limit. In `out-exit-row`'s box (cells of 2.5 mm along the
    path) `print-ds = 2.5e-3` writes 35 to 37 rows per parcel at gas order 1 and 39 to 49 at gas order 2.
    `print-ds = 2.25e-3`, clear of the spacing, writes 61 at both: a row at every crossing.

## Scatter cloud

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `fsample-traj` | `100` | the number of markers per injection stream. A parcel writes $\dot n_\mathrm{ref}/\Delta N$ markers per second, $\dot n_\mathrm{ref}$ its number rate at entry and $\Delta N$ the quantum this key sets |
| `scatter-floor` | `0.1` | the floor $F \ge 0$ that keeps sparse streams visible: a parcel whose number rate is below $F$ times its material's mean writes markers at that floor (at least $F$ × `fsample-traj` per domain transit), with weights scaled down so the cloud stays unbiased. `0` turns it off. A negative value, a list or a word stops the run |

A breakup child keeps its parent's rate.

How the markers are placed and weighted: [Scatter cloud](../reference/output-files.md#scatter-cloud).

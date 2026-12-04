# Output

What IGLOO writes in `OUTPUT/`, and how often. The keys are in `[IGLOO-IO]`. What each file holds, column by column, is
in [Output Files](../reference/output-files.md).

## Which files

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `out-file` | `E+S` | which fields: `E` the Eulerian fields of the particles, `S` the source fields of the gas, `E+S` both (also `S+E`, `ES`, `SE`, `ALL`, `both`, any case). Another word stops the run |
| `out-traj` | `on` | the trajectory files |
| `out-scatter` | `on` | the scatter cloud |
| `out-time` | `off` | `on` adds the parcel's time [s], after the column `ID`, to every trajectory and exit row |
| `plane-x` | — | planes normal to $x$ at the listed positions [m], e.g. `plane-x = 0.001 0.18`: one record per crossing in `planes-<mat>.dat` ([Plane crossings](../reference/output-files.md#plane-crossings)). An empty value or a word that is not a number stops the run |
| `timers` | `off` | `on` prints the wall time of each phase, the parcel counts and the load balance after each write ([Parallelization](../../development/parallelization.md#per-phase-timers)) |

The exit records (`outloc-<mat>.dat`) are always written.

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

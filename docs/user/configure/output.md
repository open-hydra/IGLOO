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
| `wall-variables` | — | the groups of impact values `wall.tec` holds, any of `mech`, `thermo`, `adim`; `all` for the three, `none` for none ([The wall file](#the-wall-file)). Another word stops the run |
| `out-time` | `off` | `on` adds the parcel's time [s], after the column `ID`, to every trajectory and exit row |
| `plane-x` | — | planes normal to $x$ at the listed positions [m], e.g. `plane-x = 0.001 0.18`: one record per crossing in `planes-<mat>.dat` ([Plane crossings](../reference/output-files.md#plane-crossings)). An empty value or a word that is not a number stops the run |
| `timers` | `off` | `on` prints the wall time of each phase, the parcel counts and the load balance after each write ([Parallelization](../../development/parallelization.md#per-phase-timers)) |

The exit records (`outloc-<mat>.dat`) are always written.

## Row variables

`traj-variables` chooses what a row of `trajectories-<mat>.dat`, `scatter-<mat>.dat` and `snapshot-<mat>.dat` holds,
the way `wall-variables` does in MOSE: by groups. Every row holds `X Y Z`, the diameter `d_p`, the particle mass `m_p`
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

## The wall file

`OUTPUT/wall.tec` describes what hits the walls: one zone per block face holding a wall cell, in MOSE's wall-file
layout, the values at the centres of the face cells. A wall cell is a dispersed-phase wall (code 301), a chimera face
toward a block of another phase (104), or a connection toward another phase with no partner cell (103). The file is
written with `wall-variables`, with [`[IGLOO-Erosion]`](erosion.md), or with both.

```ini
[IGLOO-IO]
wall-variables = mech thermo adim
```

Every file holds the incident mass flux `g-<mat>` [kg/(m² s)] of each material; `[IGLOO-Erosion]` adds `er-<mat>` before
it and `rdot` after it. Then come the groups asked for, in this order, each value once per material. A value is the
mean over the parcels of the material that hit the cell, weighted by their mass flow; it is 0 where none hit.

| Group | Variable | Meaning | Unit |
| :--- | :--- | :--- | :---: |
| `mech` | `v-<mat>` | the speed at impact, $v$ | m/s |
| | `vn-<mat>` | its component along the wall normal, $v_n$ | m/s |
| | `alpha-<mat>` | the angle of impact from the wall surface, $\arcsin(v_n/v)$ | deg |
| | `d-<mat>` | the diameter, $d$ | m |
| `thermo` | `T-<mat>` | the temperature | K |
| `adim` | `We-<mat>` | the Weber number of the impact, $\rho_p v_n^2 d/\sigma$ | — |
| | `Oh-<mat>` | the Ohnesorge number, $\mu_p/\sqrt{\rho_p \sigma d}$ | — |
| | `Re-<mat>` | the Reynolds number of the impact, $\rho_p v_n d/\mu_p$ | — |
| | `St-<mat>` | the Stokes number of the collision, $\rho_p v_n d/(9\mu_g)$, $\mu_g$ the gas viscosity where the parcel leaves | — |

$\rho_p$, $\sigma$ and $\mu_p$ are the particle's density, surface tension and liquid viscosity at its temperature:
`sigma` and `mu-liq` of [`[IGLOO-Phase]`](../phase.md), or the `Sigma` and `Viscosity` columns of `properties.dat`. A
material without one of them gets 0 for the numbers that need it.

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

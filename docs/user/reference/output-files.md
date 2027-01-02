# Output Files

What each file of `OUTPUT/` holds. [Output](../configure/output.md) says how to choose the files and their rows.

| File | Holds | Written |
|---|---|---|
| `trajectories-<mat>.dat` | [the trajectories](#trajectories) | unless `out-traj = off` |
| `scatter-<mat>.dat` | [a cloud of markers](#scatter-cloud) that shows where the drops are | unless `out-scatter = off` |
| `outloc-<mat>.dat` | [where and how each parcel ended](#exit-locations) | always |
| `injection-<mat>.dat` | [each parcel's state at injection](#injection-records) | unless `out-injection = off` |
| `snapshot-<mat>.dat` | [each parcel still inside](#snapshot-at-an-end-time) at `time-end` | with `time-end` |
| `planes-<mat>.dat` | [the crossings of planes](#plane-crossings) | with `plane-x` |
| `source.tec`, `euler<fam>.tec` | [the fields on the mesh](#field-output) | as `out-file` says |
| `wall.tec` | [the erosion of the walls](#field-output) | with `[IGLOO-Erosion]` |

How the names are built: [Names of the files](../case-directory.md#names-of-the-files). With
`particle-format = binary` each particle file is `<kind>-<mat>.bin` instead ([Binary particle files](#binary-particle-files));
with `field-format = szplt` each grid file is `.szplt`.

## The order of the particle files

A parcel's rows reach the particle files (trajectories, scatter cloud, exit locations, injection records, snapshot,
plane crossings) when
its integration ends, one block per file. Every file holds the blocks in parcel order: by group, then parcel ID (in
block mode, a parcel's pieces then by segment; two items of one key, which a steady sweep writes while its gas
changes, by rank, then in the rank's file order). For
one executable and one input, the files are therefore the same bytes at every thread count and, merged, at every MPI
rank count. The time-accurate files under an owner map (block mode) are the exception named below: the exit records and
the snapshots of such a run hold the same rows and values as the one-rank run's, in another order.

- **Memory.** A block that is ready before those of the parcels ahead of it waits for them: in memory within a budget
  over all the files, and beyond it in a scratch file deleted when the file closes. The budget is 64 MiB;
  `IGLOO_IOBUF_BYTES` in the environment sets it (an integer ≥ 0, in bytes).
- **A crash** leaves no rows for the parcels being integrated, nor for those whose blocks were waiting.

**Parcel IDs** are 64-bit integers. In the text files an ID column is 20 characters wide (the plane file's ID and
parent 2 × 20), which holds every ID, in a time-accurate run (its IDs grow with every release) and, in a steady sweep,
for a material that sheds breakup children or whose largest possible ID is above 9 999 999 (its pinned parcels, its
burnout residues and its births: the IDs run from 1 to their count). Every other material keeps 8 characters (the plane
file's ID and parent 10 each). Either way an ID prints whole and with a blank before it, so a reader that splits a row
on blanks gets each of its columns. The binary particle files hold every ID exactly; the header names the ID column's
text width (`I8` or `I20`; the plane file's `I10` or `I20`). A breakup child's ID is computed from its
parent's ID and its position on the parent's shed list (`childID`), the same at every rank count.

## Trajectories

`OUTPUT/trajectories-<mat>.dat` has one Tecplot ordered zone per parcel and periodic image. Its columns:

```
"X" "Y" "Z" "U" "V" "W" "T" "d_p" "m_p" "ID"
```

| Extra column | When |
|---|---|
| `"time"`: the parcel time [s], the eleventh column | `out-time = on` |
| `"f"`: the [frozen fraction](#frozen-fraction) | a material that solidifies |
| `"T<sub>s"`: the surface temperature [K] of the parabolic profile at the row's state, with six decimals (the boiling temperature in the boiling branch of `boiling = ZGR`) | `liquid-conduction = P2T` |

Under `P2T` the column `T` is the droplet's mean temperature. No other file carries the surface temperature.

### The rows

The columns below are the default. [`traj-variables`](../configure/output.md#row-variables) drops `U V W` or `T` and adds
non-dimensional numbers at the end of the row, here and in the scatter cloud and the snapshot.

- **The first row** is the injection, and **the last** the stop (a boundary exit, a burnout, a solver failure, a guard,
  `time-end`), with the state of the exit record. A parcel that is never integrated, because no cell holds its
  injection point, writes no row and no zone.
- **Between them** `print-ds`, `print-dtime` or `print-dcell` adds rows
  ([Trajectory rows](../configure/output.md#trajectory-rows)). With neither `print-ds` nor `print-dtime` nor
  `print-dcell`, there are only the first and the last.
- **A periodic (201) wrap and a wedge's sector fold** each write two rows at the same time, the state before the
  transport and after it. With `print-dcell` the fold writes none, and a wrap counts as one cell crossing, at either
  `gas-order`.
- **A breakup child** starts with its birth state, written before its first step: its parent's position, velocity and
  temperature at the shed, and its own diameter and mass.
- **A combustion residue** starts with its birth state too, in the file of the carried material: its parent's
  position, velocity and temperature at the burnout, and its own diameter and mass.

Rows fall on segment ends. A segment ends where the parcel leaves its cell (with `gas-order = 2` also its dual cell),
reflects or folds, or at an event of the solver (a breakup, a phase change).

### The zones

Each zone holds one parcel's rows in time order:

```
ZONE T="Mat <mat> Group <g> ID <id> parent <pid>", I=<rows>, ZONETYPE=ORDERED, DATAPACKING=POINT
```

- `parent` is the ID of the parcel a breakup child was shed from, or a combustion residue was born of (in the burning
  material). It is 0 for an injected parcel.
- **A periodic (201) wrap** ends the zone, so that no line of a plot crosses the domain. The parcel continues in a new
  one, titled `… parent <pid> image <k>` with k the number of wraps so far. The zone ends on the exit row and the next
  begins with the re-entry row (with `print-dcell`, with the first row written after the wrap). An image without rows
  is left out. A wedge's sector fold does not split the zone.
- **In block mode** (an owner map, several ranks) a steady sweep stops a parcel at a rank face and the next sweep
  continues it on the next rank: each rank's piece of its trajectory is a zone of its own, titled `… parent <pid>
  segment <s>` (before ` image <k>`), s = 0, 1, … the rank faces passed before the piece. `tests/tools/rank_compare.py`
  joins the pieces.
- The zones follow by group, then parcel ID, then segment, then image, whatever the thread and rank counts.

## Scatter cloud

`OUTPUT/scatter-<mat>.dat` is a cloud of markers along the parcels' paths. Its columns are `X Y Z U V W T d_p m_p ID`,
then `f` for a solidifying material, then `weight`: the real droplets the marker stands for.

In the steady state the run describes, the weights of the markers inside a region sum, approximately, to the droplets
the region holds, as $n_p V$ does cell by cell with the Eulerian number density `n_p` of `euler<fam>.tec`.

**How many markers.** A parcel writes $\dot n_\mathrm{ref}/\Delta N$ markers per second of its residence:

- $\dot n_\mathrm{ref}$ is the number rate it entered with. A breakup child keeps its parent's. A combustion residue
  takes its own at birth, against its material's $\Delta N$.
- $\Delta N$ (`dNscat` in the log) is sized so that the cloud holds about `fsample-traj` markers per injection stream:
  $\Delta N = \dot N\, \tau_\mathrm{ref} / (\texttt{fsample-traj} \cdot n_\mathrm{streams})$, with $\dot N$ the
  material's number flow at injection, $n_\mathrm{streams}$ its stream count, and $\tau_\mathrm{ref}$ the diagonal of
  the mesh's bounding box over the streams' mean injection speed. The run prints it: `scatter cloud [<mat>]: dNscat=`.
  A stream at an assigned position without `temp0` or a velocity counts at the gas state at its injection point (at
  gas order 2 interpolated there), as it is injected.

**Where they fall.** The k-th marker falls at $t_b + (k - \phi_p)\,\Delta N/\dot n_\mathrm{ref}$, with $t_b$ the
parcel's birth time and $\phi_p$ its phase: $\mathrm{frac}(\mathrm{ID}\,\varphi)$, $\varphi = 0.618…$ the fractional part
of the golden ratio; for a breakup child the top 53 bits of splitmix64's finalizer of its ID, over $2^{53}$ (the
first children of consecutive parents lie 1000 apart, so their $\mathrm{frac}(\mathrm{ID}\,\varphi)$ step by 0.034,
and above $2^{53}$ a double holds no fraction of $\mathrm{ID}\,\varphi$). This is inside a step of the solver: the
position is that of the step's cubic Hermite interpolant, and the other columns are linear in the step.

**The weight** is $\Delta N\, \dot n_p/\dot n_\mathrm{ref}$, with $\dot n_p$ the parcel's number rate at the marker: it
is $\Delta N$ while the rate is the entry one.

**The floor.** The rates of one material's streams can span orders of magnitude (a polydisperse inlet:
$\dot n \propto 1/d^3$). $\dot n_\mathrm{ref}$ is therefore raised to a floor, `scatter-floor` ($F$, default 0.1) times
the material's mean stream rate $\dot N/n_\mathrm{streams}$; a rate within $10^{-6}$ of the floor keeps its own. Every
parcel then writes at least $F$ × `fsample-traj` markers per transit time $\tau_\mathrm{ref}$, and the weights keep the
cloud unbiased.

!!! note "Short-lived children"
    A breakup child writes at its lineage's rate, so a short-lived one can hold no marker. At the default floor 26 of the
    726 parcels of `scatter-placement` hold none, all of them children (280 without the floor, 12 of them injected
    streams), and the summed weight is 0.019 % below its Eulerian moment. The expected weight of such a child is right,
    its phase $\phi_p$ being spread uniformly over $[0, 1)$ by the hash of its ID, but it is resolved coarsely.

## Exit locations

`OUTPUT/outloc-<mat>.dat` holds one record per particle, written where its integration stopped:

| Column | Holds |
|---|---|
| `X Y Z` | the position |
| `T` | the temperature |
| `|u_p|`, `alpha` | the speed and the impact angle |
| `mdot` | the mass flow ([below](#the-mass-flow-of-the-exit-record)) |
| `Af` | the area of the face |
| `ID` | the particle's ID |
| `time` | the time, with `out-time = on` |
| `bc` | the boundary code of the face the particle left through, as in the boundary file (`400`, `301`, `102`, `100`, …) |
| `d_p` | the diameter |
| `f` | the frozen fraction, for a solidifying material |

- **`bc` is 0** when the integration stopped inside the domain: `time-end`, evaporated or burnt out, stuck in a cell or
  without progress, the outer iteration cap, an ODE-solver failure, a non-finite state, or a failure on another MPI
  rank. The record is then the particle's state at the stop.
- **A particle that is never integrated**, because no cell holds its injection point, records its injection point,
  speed 0 and t = 0. Its temperature and mass flow are the stream's for an assigned position, and 0 for a stream
  injected from a boundary face.
- **With `probe-ids`** only the listed particles are integrated and recorded.
- **In a time-accurate run** ([The step interface](../../development/coupling.md#the-step-interface)) `time` is the
  simulation time of the step the parcel ended in, and `M` its mass.

### The mass flow of the exit record

| ODE model | `mdot` |
|---|---|
| 1, 3, 6 and 7, whose stream mass changes only at a breakup event | the flow the parcel carries at exit |
| 4 (evaporation with ODE breakup) | the flow at exit, $\dot n_p m$, after evaporation and stripping (a drop consumed in the domain leaves with its remnant) |
| 2, 5 and 8, whose drops lose mass to evaporation or combustion | the injected flow (a breakup child's birth flow) |

## Injection records

`OUTPUT/injection-<mat>.dat` holds one record per injected parcel, one zone per injection group: the parcel's state as
it enters the domain, before its first step.

| Column | Meaning | Unit |
| :--- | :--- | :---: |
| `X Y Z` | the injection position | m |
| `U V W` | the injection velocity | m/s |
| `T` | the temperature | K |
| `d_p`, `m_p` | the diameter and the mass of one particle | m, kg |
| `mdot` | the mass flow of the parcel's stream | kg/s |
| `npdot` | its number rate, `mdot`/`m_p` | 1/s |
| `ID` | the parcel's ID, that of its trajectory and exit record | |

A parcel that is not integrated (no cell holds its injection point) has no injection record: its exit record says so.
A breakup child or a burnout residue is born, not injected, and has none either. `out-injection = off` drops the file.

## Snapshot at an end time

With [`time-end`](../configure/run-control.md#when-a-parcel-stops), a particle still inside at that time:

- gets a last trajectory row at `time-end` exactly;
- writes its state to `OUTPUT/snapshot-<mat>.dat`, one row per particle with the trajectory columns and the time
  (`X Y Z U V W T d_p m_p ID time`, then `f` for a solidifying material);
- has an exit record with code 0 and the same position, speed and time.

A particle that leaves earlier writes its exit record as usual. The sources and the Eulerian fields then cover the
interval from injection to `time-end`.

## Files of a time-accurate run

With `[IGLOO-Numerics] time-accurate = true` ([Time-accurate runs](../configure/numerics.md#time-accurate-runs)):

- `outloc-<mat>.dat` (`.bin`): the exit records of the whole run, `X Y Z T |u_p| alpha M Af ID time bc d_p` (`M` the
  parcel's mass, `time` the simulation time of the step it ended in), under one zone `Zone T="Mat <mat> exits"`, in
  the order the parcels leave, step after step: on one rank each step's records by group, then by the parcel's slot
  (a released parcel takes a freed slot, so a later ID can come first), in block mode by group, then parcel ID; a run
  continued from a binary population file cuts it back in place to what it held when that file was written (the rows
  the run before it wrote after its save are dropped with one notice), then appends to it (a binary file keeps its
  one header); at its first step, before any file is changed, it stops on a file of other columns, on one it cannot
  read or, to cut it or widen its header, cannot write, on one that does not match the length and check the
  population file recorded ([A continued run's records](../../development/coupling.md#a-continued-runs-records)), or
  when the file of the other particle format
  holds this run's records: a continued run keeps the format of the run before it. A file whose ID column is 8 characters wide (IGLOO 2.3) is continued too: a text file
  keeps its rows at 8 and goes on at 20 (a reader that splits on blanks reads both while the old rows' IDs are at most
  9 999 999: IGLOO 2.3 printed a larger one against the field before it, and those rows stay as they are), a binary
  file keeps its rows and its header takes the width `I20`, its one difference from this run's columns (IGLOO 2.3
  then no longer continues it); a new run whose first step could not write it begins it at the next step
  that does, never appending to the previous run's file; a step whose rows do not fit leaves none of them (the record
  cut back to its size before the step, or the file it began removed, or emptied when it is a link to a file or its
  removal is refused, a pipe or a device kept as it is);
- `snapshot-<mat><tag>.dat` (`.bin`) at each output: every parcel in flight, `X Y Z U V W T d_p N ID time` (`N` the
  number of particles of the parcel, `time` the simulation time of the output), a zone per group, the parcels in slot
  order (block mode: by group, then parcel ID; the same parcels and values as the one-rank file);
- `injection-<mat>.dat` (`.bin`), with `[IGLOO-BC] parcels-per-cell` > 0 and `out-injection` on: one row per
  release, `X Y Z U V W T d_p m_p M N ID time` (`M` the parcel's mass, `N` its number of particles, `time` the
  simulation time of the step it is released at), under one zone `Zone T="Mat <mat> releases"`, written at each
  step's start in site order; created with its header at a run's first step (or at the next step that writes it,
  when the first could not), replaced by a new run and, by a continued one, cut back and appended to with the exit
  records' checks.

`igloo_particles.py --to-tec` of a binary exit file writes its one zone and its rows in file order.

## Plane crossings

`plane-x = x1 x2 …` [m] in `[IGLOO-IO]` lists planes normal to x (the axis of a wedge mesh). `OUTPUT/planes-<mat>.dat` then holds one record per crossing of a listed plane by a parcel, one zone per injection group:

```
"plane" "X" "Y" "Z" "U" "V" "W" "T" "d_p" "m_p" "mdot" "npdot" "f" "ID" "parent" "time" "dir"
```

| Column | Content |
| :--- | :--- |
| `plane` | the plane's index in the `plane-x` list (1, 2, …) |
| `X` | the plane's position, as listed |
| `Y Z`, `U V W`, `T` | the parcel's position, velocity and temperature at the crossing |
| `d_p m_p` | the droplet diameter and mass |
| `mdot` | the stream's mass flow [kg/s] |
| `npdot` | the stream's number rate [1/s] |
| `f` | the frozen fraction; 0 for a material that does not solidify (one layout for every material) |
| `ID` | the parcel's ID |
| `parent` | the ID of the parcel that shed it (a breakup child); 0 for an injected parcel |
| `time` | the parcel time [s] at the crossing |
| `dir` | +1 for a crossing toward +x, −1 for one back |

Every step the integration keeps is checked against every plane: a step from $x_a$ to $x_b$ crosses the plane at $X$ forward when $x_a < X \le x_b$ and backward when $x_a \ge X > x_b$, and the record holds the state interpolated linearly between the step's ends at $X$. A plane on a cell face or on the outlet face is crossed by the step that ends on the face. A periodic transport or a fold at a wedge's side moves a parcel between steps: it crosses no plane.

`mdot` and `npdot` follow the ODE model. For models 3 and 7 the number rate is an ODE state and `mdot` is the stream's flow over the step; for models 2, 4, 5 and 8 `mdot = npdot·m_p` (metal and cap for model 8), with the number rate the stream's (2, 5, 8) or the state (4); for models 1 and 6 both are the stream's. The forward records' `mdot` minus the backward ones' is the mass flow through the plane: a breakup child carries the flow its parent shed, and its `parent` names that parcel.

A zone's records follow by parcel ID, each parcel's in the order of its crossings, whatever the thread and rank counts; under MPI the ranks' files are merged into one `planes-<mat>.dat`, as for the other particle files.

`scripts/psd_plane.py` prints the size statistics of one plane:

```bash
python3 scripts/psd_plane.py OUTPUT/planes-A.dat --plane 2 [--rmin R0] [--rmax R1] [--net]
```

Each record weighs $w_n$ = `npdot` (number flow), $w_v$ = `npdot`$\cdot\pi d^3/6$ (volume flow) and $w_m$ = `mdot` (mass flow). Only forward crossings count; `--net` adds the backward ones with their weights negated. $r = \sqrt{Y^2 + Z^2}$ selects a disc (`--rmax`) or an annulus (`--rmin` and `--rmax`), the bounds included. The tool prints the record counts, the three flows, the mean diameters $D_{10} = \sum w_n d/\sum w_n$, $D_{32} = \sum w_n d^3/\sum w_n d^2$ and $D_{43} = \sum w_n d^4/\sum w_n d^3$, and the 10, 50 and 90 % diameters of the number, volume and mass weightings (`dn10` … `dm90`; `dv50` is the volume median diameter): the records sorted by $d$ (equal diameters in file order), record $k$ at the Hazen position $p_k = (C_k - w_k/2)/W$ of its cumulative weight $C_k$ in the total $W$, $d$ linear between consecutive positions and held at the first and last record's value beyond them.

## Frozen fraction

A material that solidifies (`solidification = on`) adds a column, `"f"`, to every row of its trajectory, exit, scatter and snapshot files (in the scatter cloud it comes before `weight`): the parcel's frozen mass fraction at the row's state, 0 all liquid, 1 all solid, written with six decimals. A material that does not solidify writes no `f`. The files carry no phase column: the phase follows from `f`, the row's temperature `T` and the material's `T-melt` $T_m$:

| Phase | Where |
| :---: | :--- |
| 3, solid | `f = 1` |
| 2, freezing or melting plateau | `0 < f < 1` |
| 1, undercooled liquid | `f = 0` and `T < T_m` |
| 0, liquid | `f = 0` and `T ≥ T_m` |

At six decimals the rule misreads only a plateau state within 5e-7 of `f = 0` or `f = 1`, which is the boundary state itself (all liquid or all solid at $T_m$). The test tools carry the rule as `solid_phase(f, T, Tmelt)` in `tests/tools/datcols.py`.

## Binary particle files

With `[IGLOO-IO] particle-format = binary` every particle file is `<kind>-<mat>.bin`: a header, then rows of one
fixed size, in the order of the text file (by group, then parcel ID; a trajectory's rows in time order). Row $k$
(from 0) starts at byte $H + kR$. The values are those the text file prints, unrounded: 64-bit IEEE reals, and
64-bit integers for the integer columns. Every number is little-endian.

| Offset [bytes] | Type | Field |
|---|---|---|
| 0 | 8 characters | `IGLOOPRT` |
| 8 | int32 | version, 1 |
| 12 | int32 | the file: 1 trajectories, 2 outloc, 3 planes, 4 snapshot, 5 scatter, 6 injection |
| 16 | int64 | $H$, the header's size, a multiple of 8 |
| 24 | int64 | $R$, a row's size, $8C$ |
| 32 | int32 | $C$, the columns |
| 36 | int32 | $G$, the material's groups |
| 40, 44, 48 | int32 | the lengths of the material name, of the text file's `variables=` line and of the zone line of a file with one zone (the scatter file, a time-accurate run's exit records; 0 for the other files) |
| 52 | int32 | 0 |
| 56 | $C$ × 32 characters | per column: its name (16), its type, `<i8` or `<f8` (8), its edit descriptor in the text file (8; `-` for a column the text file holds in its zone lines) |
| $56 + 32C$ | characters | the material name, the `variables=` line, the zone line; zero bytes up to $H$ |

The columns are those of the text file's `variables=` line, named without their Tecplot markup (`d_p`, `|u_p|`,
`alpha`), after `group`, the parcel's group; a trajectory row also carries `parent` and `image` after `group`, the
fields of the text file's zone title (`image` 0 for the first image, $k$ after the $k$-th wrap through a periodic
face). The integer columns are `group`, `parent`, `image`, `ID`, `bc`, `plane` and `dir`. `ID` and `parent` hold the
64-bit ID exactly; in the others an integer field that holds no integer below $2^{53}$ in magnitude (NaN, an infinity,
$|x| \ge 2^{53}$) is $-(2^{63}-1)$. An integer wider than its text column (asterisks in the text file) is stored as its
value.

`scripts/igloo_particles.py` reads them: `head, rows = read(path)` gives the header and a numpy structured array,
one field per column; `igloo_particles.py <file>.bin --to-tec <file>.dat` writes the text file (its rows at the
text file's precision; a `-0.0` takes the sign gfortran prints).

Under MPI each rank writes its shard and the root merges the shards into the file, which is the same bytes at every
rank and thread count.

## Field output

At the end of a sweep IGLOO writes its fields on the mesh:

| File | Content |
|------|---------|
| `source.tec` | Gas-coupling source terms: mass, momentum, energy deposition per cell |
| `euler<fam>.tec` | Equivalent Eulerian fields per particle family: density, velocity, temperature, number density (`rho_p u_p v_p w_p T_p n_p`) |
| `wall.tec` | With `[IGLOO-Erosion]`: one zone `B<b>F<f>` per block face holding a wall cell, on the face's nodes; per cell the incident mass flux `g-<mat>` [kg/(m² s)] of every material, then the eroded mass flux `g-ero` [kg/(m² s)] and the recession rate `rdot` [m/s] ([Wall erosion](../configure/erosion.md#the-wall-file)); not mollified |

`source.tec` and `euler<fam>.tec` are mollified by a local binomial smoother (controlled by `mollify` and `mollify-passes` in `[IGLOO-Numerics]`) to reduce deposition noise.

They are ASCII Tecplot files in BLOCK packing: the coordinates at the nodes, then the variables at the cells, one value per line in `E25.17E3`, the bytes ORION's writer writes. A stream writer formats the values many at a time on every OpenMP thread and writes them in large blocks; `IGLOO_TEC_FAST=0` in the environment writes them with ORION's writer; so does a run whose stream writer declines the blocks, which prints `[IGLOO] <file> written by ORION's writer`. A file the stream writer could not write (a full disk) is a warning and is not written again by ORION's writer.

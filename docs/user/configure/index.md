# Configure

IGLOO is configured with one file, `input.ini`, in the case directory. This page answers **"how do I switch X on?"**:
find your goal in the table, copy the key, and follow the link for the rules that go with it. New to the file? Start
with [Input File Basics](../input.md).

## Find your switch

### Run control

| To get | Set | In | Page |
|---|---|---|---|
| **The gas from a file** | `gas-file = INPUT/<file>` | `[IGLOO-IO]` | [Gas Field & Coupling](../gas-field.md#the-gas-file) |
| **Every parcel stopped at a given time** | `time-end` | `[IGLOO-Parameters]` | [Run Control](run-control.md#when-a-parcel-stops) |
| **Other random draws** | `seed` | `[IGLOO-Parameters]` | [Run Control](run-control.md#random-draws) |
| **A few parcels only** (to debug) | `probe-ids = 1 2 6-9` | `[IGLOO-Parameters]` | [Run Control](run-control.md#a-few-parcels-only) |
| **Settings read again at every sweep** | the keys of the page | `[IGLOO-Parameters]`, `[IGLOO-Numerics]` | [Runtime Changes](runtime-changes.md) |

### Parcels and materials

| To get | Set | In | Page |
|---|---|---|---|
| **More or fewer parcels on an inlet** | `ds`, `fsample`; `mdot-max` | `[IGLOO-BC]`; `[IGLOO-Numerics]` | [Parcel Injection](injection.md#on-the-inlet-faces) |
| **Parcels at given points** | `x`, `y`, `z`, `mdot`, `diam` | `[IGLOO-BC]` | [Parcel Injection](injection.md#at-given-points) |
| **A distribution of sizes** | a size law or a file, on the inlet | `bc.txt` (ATLAS) | [Inlets](../boundaries/inlets.md#sizes) |
| **Several materials** | one line per material | `phase.txt` | [Phase & Material Data](../phase.md#the-phase-file) |
| **Properties against temperature** | a zone per material | `properties.dat` | [Phase & Property Files](../reference/phase-format.md#the-property-table) |
| **A name for the files of the phase** | `phase = <name>` | `[IGLOO-Parameters]` | [Case Directory](../case-directory.md#names-of-the-files) |

### Physical models

| To get | Set | In | Page |
|---|---|---|---|
| **Drag**, **convective heat** | `drag`, `heat-transfer` (both required) | `[IGLOO-Physics]` | [Drag, Heat & Radiation](drag-heat.md) |
| **Radiation** | `emissivity` > 0 | `[IGLOO-Phase]`, the phase file or the table | [Drag, Heat & Radiation](drag-heat.md#radiation) |
| **Gravity** | `body-accel = gx gy gz` | `[IGLOO-Physics]` | [Drag, Heat & Radiation](drag-heat.md#body-acceleration) |
| **Evaporation** | `evaporation = <model>` and its constants | `[IGLOO-Physics]`; `[IGLOO-Phase]` and `[IGLOO-Evaporation]`, or the phase file | [Evaporation & Boiling](evaporation.md) |
| **Conduction inside the drop**, **boiling** | `liquid-conduction`, `boiling` | `[IGLOO-Physics]` | [Evaporation & Boiling](evaporation.md) |
| **Solidification** | `solidification = on` and its constants | `[IGLOO-Physics]`; `[IGLOO-Solidification]`, or the phase file | [Solidification](solidification.md) |
| **Combustion** | `combustion = direct` or `Beckstead` and its constants | `[IGLOO-Physics]`; `[IGLOO-Combustion]`, or the phase file | [Combustion](combustion.md) |
| **A drop that keeps what it burns into** | `carry = constant` or `Gallier21` | `[IGLOO-Physics]` | [Combustion](combustion.md#a-carried-material) |
| **Breakup** | `breakup = <model>` | `[IGLOO-Physics]` | [Breakup](breakup.md) |
| **Wall erosion** | an `[IGLOO-Erosion]` section | `[IGLOO-Erosion]` | [Wall Erosion](erosion.md) |

### Numerics

| To get | Set | In | Page |
|---|---|---|---|
| **The gas at second order** | `gas-order = 2` (the default) | `[IGLOO-Numerics]` | [Numerics](numerics.md#the-gas-at-a-parcel) |
| **Unsmoothed fields** | `mollify = off` | `[IGLOO-Numerics]` | [Numerics](numerics.md#smoothing-the-fields) |
| **Another integrator or tolerance** | `ode-solver`, `relative-tol`, `absolute-tol` | `[IGLOO-Numerics]` | [Integrator & Tolerances](../advanced/integrator.md) |
| **Parcels that slide on a symmetry plane** | `graze-standoff`, `corner-clear` | `[IGLOO-Numerics]` | [Grazing Reflections](../advanced/reflections.md) |

### Output

| To get | Set | In | Page |
|---|---|---|---|
| **Only some of the files** | `out-file`, `out-traj`, `out-scatter`, `out-injection`, `traj-variables`, `wall-variables` | `[IGLOO-IO]` | [Output](output.md#which-files) |
| **More rows in a trajectory** | `print-ds`, `print-dtime` or `print-dcell` | `[IGLOO-IO]` | [Output](output.md#trajectory-rows) |
| **The flow through a plane** | `plane-x` | `[IGLOO-IO]` | [Output](output.md#which-files) |
| **The time each phase takes** | `timers = on` | `[IGLOO-IO]` | [Log & Timing](../log.md#time-a-run) |

## How `input.ini` is organised

| Section | Contents | Page |
|---|---|---|
| `[IGLOO-Parameters]` | The name of the phase, the end time, the random draws, a subset of parcels | [Run Control](run-control.md), [Case Directory](../case-directory.md#names-of-the-files) |
| `[IGLOO-IO]` | The gas file and the output | [Gas Field & Coupling](../gas-field.md#the-gas-file), [Output](output.md) |
| `[IGLOO-Numerics]` | Gas sampling, smoothing, the integrator, the reflections | [Numerics](numerics.md), [Advanced Setup](../advanced/index.md) |
| `[IGLOO-Physics]` | The models, and the body acceleration | [Physical Models](models.md) |
| `[IGLOO-Phase]` | The properties of the liquid and its emissivity | [Material Constants](constants.md#constants-of-the-properties) |
| `[IGLOO-Evaporation]` | The vapour and its interface with the drop | [Evaporation & Boiling](evaporation.md) |
| `[IGLOO-Combustion]` | The constants of the burning models and of the carried material | [Combustion](combustion.md) |
| `[IGLOO-Solidification]` | The constants of the solidification | [Solidification](solidification.md) |
| `[IGLOO-Breakup]` | The constants of the breakup models | [Breakup](breakup.md) |
| `[IGLOO-BC]` | Where the parcels start | [Parcel Injection](injection.md) |
| `[IGLOO-Erosion]` | The erosion of the walls; the section switches it on | [Wall Erosion](erosion.md) |

Every key, with its default and allowed values, is in the [Parameter Registry](../reference/registry.md).

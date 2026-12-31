# Contracts & Robustness

Checks with no physics and no curve: values that must not drift, inputs that must be refused, a
solver that gives up cleanly, files read and written exactly, and runs that repeat across sweeps,
threads and MPI ranks.

| Group | What it pins | Gates |
|---|---|---|
| [Value pins](#value-pins) | published correlation values at fixed inputs | 3 unit tests |
| [Refusals](#refusals) | inputs the solver must refuse at setup | 115 cases |
| [Solver failures](#solver-failures) | a parcel the ODE solver gives up on | 6 cases |
| [Input and files](#input-and-files) | the input reader, the property table, the gas and grid files | unit tests + e2e |
| [Repeatability](#repeatability) | two sweeps, thread counts | 16 two-sweep + 5 thread gates |
| [MPI](#mpi) | rank-count invariance, block mode | 90 entries, MPI build only |

---

## Value pins {#value-pins}

`test_drag_probes`, `test_heat_probes`, `test_evap_probes` · unit

They hold specific values — the Putnam and Wen–Yu plateaus, finite Crowe and Hermsen drag at high
$\mathrm{Re}$ and $\mathrm{Ma}$, JAXA1 without a $\mathrm{Nu} = 2$ floor, the d²-law/CEM ratio — so a
change of any constant turns them red. They verify no model; they pin the transcription. See
[Drag](drag.md#drag-laws), [Heat](heat.md#nusselt-laws) and
[Evaporation](evaporation.md#evaporation-closures).

---

## Refusals {#refusals}

`tests/infrastructure/refusals/*`, `tests/erosion/refusals/*` · contract

An invalid input must stop the solver at setup with exit code 128, the `error stop` message on
standard error, nothing injected and no output. The checker is shown to catch a healthy case, so it
cannot pass vacuously. All 137 are refused (136 in a build with TecIO, where `refuse-field-format-szplt` is the
solver case `field-format-szplt`); one more case, `stop-delta-march-nonfinite`, stops at the first parcel's
injection instead (a run-time stop, the same exit and message rule).

| Area | Refused inputs |
|---|---|
| Models | unknown drag, heat, breakup or evaporation tokens; TAB `method=3`; too few words for the materials; `gas-order = 3`; an unknown `out-file` or `ode-solver`; `max-inner-iter < 1` |
| Evaporation | `liquid-conduction = P2T` on a non-evaporating material, without `k-liq` or `mu-liq`, or with one on the line beside its column; `boiling = ZGR` without evaporation; `evaporation-interface = LK` with the d²-law, or without `alpha-e`; the boiling temperature under both names; a non-positive `boiling-pressure`; an `Lv` column off the `Psat` slope, or beside `latent-heat` |
| Property table | wrong zone count or temperature range; an ambiguous enthalpy datum; a malformed row; a decreasing `Psat` |
| Breakup | no surface tension or viscosity; $\sigma$ on the line beside its column; a non-positive `Sigma` |
| Solidification | no `T-melt`, `h-fus` or `cp-solid`; `T-nuc` above `T-melt`; evaporation or combustion on the material; a negative `rho-solid` |
| Combustion | Beckstead with breakup; no `K-burn` or `q-comb`; `n-burn` out of range; `X-eff` or `vapour-mass-fraction` (removed); `direct` without `T-burn` |
| A carried material | no `share`, `yield` or `carried`; a `carried` that is no material; `carried-0` out of range; an unknown law; `carry` without Beckstead; a varying `Cp`, or a relative enthalpy table |
| Constants | a value that is not one finite number (`NaN`, `Inf`, `4.5e-07,5`), in `input.ini` or on the line; one given twice; another number of values than materials; an unknown key on the line or in a section of constants; a model on the line; a `models.txt` |
| Sections of `input.ini` | a key out of its section (a constant in `[IGLOO-Physics]`, `mollify` in `[IGLOO-IO]`); a section given twice; a section that is not read (`[IGLOO-General]`, `[IGLOO-Properties]`, …) |
| Boundary file | record counts that are neither one copy nor one per family; copies that disagree; five spoiled chimera payloads; a periodic face without a periodic partner; an off-centre wedge; a pure 2D gas file; legacy headers; an empty payload; $\sum k_\rho \ge 1$ or a negative $k_\rho$; a 411/413 injection length (field 2) that is not a finite number above 0, or a 411/413 inlet under `NoDrag`; a 411/413 speed ratio that is not finite at a finite gas speed above 0 (a run-time stop at the injection, `stop-delta-march-nonfinite`); a gas file without density |
| Gas order 2 | 101 and 201 faces whose orientation integers disagree with the partner cells |
| Injection | ten defective size distributions (missing, unsorted, negative, zero radius, …) |
| Output | a malformed `plane-x`, `scatter-floor` or `body-accel` |
| Erosion | fifteen `[IGLOO-Erosion]` inputs: missing or unknown model, bad wall density, constants missing, out of range or given twice |

---

## Solver failures {#solver-failures}

`tests/infrastructure/solver-fail-*`, `inner-loop-cap`, `stuck-cell`, `rest-stop` · contract + audit + closed form

- **`solver-fail-consumed`**, **`-m4`** — an ODE tolerance double precision cannot meet forces every
  parcel out by a solver failure; each still hands its remaining mass to the gas, so the summed source
  equals the injected flow.
- **`solver-fail-refine`**, **`solver-fail-midway`** — a failure after a step was cut at a face: the
  parcel ends at its last accepted step inside the cell; the Eulerian mass and the momentum source
  still close.
- **`inner-loop-cap`** — on a mesh stretch (5 µm cells, then 5 mm) every parcel hits
  `max-inner-iter` once and ends at its last accepted step; the Eulerian mass within $10^{-5}$, and an
  evaporating sibling hands the gas its whole flow within $10^{-10}$.
- **`stuck-cell`** — the give-up guards of a parcel that does not move.
- **`rest-stop`** — 251 streams the Stokes drag stops in a gas at rest, at both gas orders in a 3-D
  and a planar box: each at $y_0 + v_0\tau$, its exit time within $\tau + 0.2$ s of
  $\tau \ln(v_0/10^{-8})$, the time its speed reaches the rest speed.

---

## Input and files {#input-and-files}

| Gate | Contract |
|---|---|
| `test_ini_pipeline` | `input.ini` → module variables through the production reader (IP1–IP5) |
| `test_material_constants` | where each constant of a material comes from, those its models take, the words of the models |
| `test_properties_reader` | `properties.dat` on six fixtures: tables from 280 K, any column order, both enthalpy datums, `Psat`, `Sigma`, `Viscosity` and the file ATLAS GPB writes; the enthalpy-to-temperature inversion |
| `test_tec_read` | the one-pass gas-file reader returns ORION's reader's values bit for bit, on every tracked file and 20 synthetic ones, at 4 buffer sizes and 4 thread counts |
| `test_tec_write`, `test_fmt`, `test_id_rows` | the grid-file writer writes ORION's bytes; the particle files' edit descriptors written without the runtime, byte for byte; a 64-bit parcel ID through a row, exact; the ID columns' width rule at its limit (9 999 999) and a steady sweep's largest ID from every group's pinned parcels and the births |
| `test_slot_order`, `test_host_assoc` | the packed property slots of the right-hand sides; internal procedures address the program's arrays |
| `ini-comment-eq` | an `=` inside a `;` comment is inert |
| `atomic-output`, `step-atomic`, `refuse-atomic-output` | a file that cannot be written (also one its close leaves shorter than written: a run-time library that loses the failure of its last buffered write) leaves the previous one and a warning, the run goes on; `atomic-output = false` writes in place; a killed run's temporary files are removed at set-up and at the normal end; `write_population`'s status; a record of the steps not begun at its first step is begun again at the next, never appended to the previous run's file; a step whose rows do not fit leaves none of them (an appended record cut back to its size before the step, a record it began removed, or emptied when it is a link to a file or its removal is refused, a pipe or a device kept as it is), and a cut-back that fails leaves the record's length unknown to the saves |
| `foreign-keys`, `foreign-keys-db`, `rad-foreign-key` | a key of IGLOO's name in another solver's section is not IGLOO's |
| `zero-group-line` | a material line with 0 groups is inert and named in the log |
| `zero-group-code-404` | a run whose lines all have 0 groups pins nothing: a code without an inlet payload runs |
| `registry-docs` | the [Input Parameters](../user/reference/registry.md) page equals DocGen's output |
| `self_test` | the verification support library itself |

---

## Repeatability {#repeatability}

`tests/repeatability` · contract

IGLOO is driven repeatedly by a parent solver as its gas evolves. Sixteen cases run one population
through `solve()` twice and require the second sweep to reproduce the first: the only gates that see
state leaking between sweeps (a stale exit code, a number rate kept from the last burnout, the
combustion product's group not emptied).

Five thread-count gates rerun cases at several `OMP_NUM_THREADS` and require the same output: each
parcel draws from its own random stream, so the particle files are the same bytes at any thread
count.

---

## MPI {#mpi}

`tests/mpi` · contract, MPI build only

The serial gates rerun under `mpiexec` with a witness that the run really is parallel, and
cross-rank comparisons: the merged particle files byte for byte the one-rank run's, the grid fields
within $10^{-12}$ of their scale, the two-sweep gates at two ranks.

Block mode (a parent's owner map, `mpi-block-*`, `mpi-handover`, `mpi-ghost-junction`, `mpi-partner-gas`, `mpi-ta-rank-*`,
`mpi-steady-rank-*`): at gas order 2 the ghost ring of every owned block is the one-rank ring word for word under
every map tried (a face met by two blocks of other ranks, flat, curved and one layer thick, a corner of four blocks,
a rank that owns none); the time-accurate step at 2 to 4 ranks gives the one-rank parcels, and its exit records and
snapshots are the one-rank rows in block-mode order; a steady sweep is the one-rank sweep from sweep K + 1 after the
last change of what it integrates (the gas, the births, the offers, the removals, the switch of the Eulerian moments)
on, K the most rank faces one trajectory crosses; a material that absorbs from an offer or loses mass to a removal
meets the one-rank sweeps at its converged state only ([Block mode](../development/parallelization.md#block-mode)). From
sweep K + 1 on the Eulerian field is compared cell by cell within the rounding bound of its deposits (a test-only tally
of every deposit's magnitude), and the hand-over line's most of one parcel is K. The block-mode
cases ran with GNU Fortran 12.2.1 and Open MPI 4.1.4, TecIO off; not with the Intel compilers or Intel MPI.

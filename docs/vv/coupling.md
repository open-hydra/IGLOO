# Coupling & Outputs

What IGLOO hands back to the gas solver and writes for the user: the source and Eulerian fields, the
body-force accumulators, the scatter cloud and the plane-crossing records. The references here are
mostly conservation identities: the trajectory can be right while the feedback is wrong, and only
these gates see it.

| Case | What it pins | Result |
|---|---|---|
| [`coupled-body`](#coupled-body) | source, Eulerian and body-force outputs together | $4\cdot10^{-7}$ |
| [Body-force accumulators](#body-accumulators) | the body force's share taken out of the source, mass-changing parcels | 25/25 per run |
| [Source conservation](#source-conservation) | the gas-order-2 source and an evaporating Eulerian field | deposited = lost |
| [Scatter cloud](#scatter) | marker count, placement and weight | 726/726 parcels |
| [Plane crossings](#plane-crossings) | records of parcels crossing planes | net flow within $1.3\cdot10^{-9}$ |
| [Output controls](#output-controls) | cadence, time limits, outputs off, exit records | pass |
| [Exchange channels](#exchange-channels) | what a coupler reads, offers and adds through `IGLOO_Mod_Exchange` | 62 gates pass |

---

## Combined outputs {#coupled-body}

`tests/infrastructure/coupled-body` · feature (closed form + audit)

- **Setup** — the `body-force` case with the Eulerian, source and body-force outputs all on: the only
  case that runs the three together.
- **Reference** — the body-force $v(x)$ unchanged, and the source totals against closed forms: the
  deposit must be the **drag reaction only**, the body-gained momentum and energy taken out.
- **Result** — agreement to $4\cdot10^{-7}$.

<figure>
  --8<-- "docs/vv/images/coupled-body.svg"
</figure>

---

## Body-force accumulators {#body-accumulators}

`tests/infrastructure/body-evap-m2`, `body-evap-m4`, `body-burn-m5` · audit

- **Setup** — evaporating (models 2, 4) and burning (model 5) drops under a body force, in both slot
  layouts. The integrals $J = \int m\,\mathrm{d}t$ and $W = \int m\,\mathbf g\cdot\mathbf v\,\mathrm{d}t$
  take the body force's share out of the source.
- **Reference** — the momentum and energy of `source.tec` telescoped against the trajectory rows,
  the lost mass valued by the mass source; the two layouts cell by cell.
- **Result** — 25/25 parcels in each run; the body work 15–240 tolerances from zero, so the check is
  not vacuous.

---

## Source conservation {#source-conservation}

`tests/evaporation/tc-box-ord2-row`, `tc-box-euler`, `euler-at-rest` · audit

- **Gas order 2** (`tc-box-ord2-row`, unit `test_source_reduction`) — the source deposited on the
  dual mesh is redistributed to the cells without loss, also for parcels that travel along a boundary
  row: the summed mass source equals the mass the parcels lost.
- **Eulerian field of an evaporating material** (`tc-box-euler`) — the density carries the parcel's
  number rate, so the per-cell $\rho_p/n_p$ equals the droplet mass read off the two rows that bound
  the cell, over 1500 cells.
- **A drop at rest** (`euler-at-rest`) — a drop with no path deposits its residence: the field holds
  $\dot n_p t_\mathrm{life}$ and $\dot n_p\,\tfrac25 m_0 t_\mathrm{life}$ of a d² drop kept at its temperature by
  Stefan blowing, and that temperature, at both gas orders; given a speed, the count and the mass do not move and the
  energy follows the path means (the present definition of a moving segment's deposit), stepping across the path
  threshold by the first segment's path mean less its time mean. A drop that nucleates at rest is weighed at its
  state before the jump to the melting point, and a burning drop that carries its oxide by its whole mass.
- **Related** — the Eulerian twins of models 5 and 6 (`burn-box-euler`, `solid-box-euler`).

---

## Scatter cloud {#scatter}

`tests/standard/scatter-*`, `tests/evaporation/scatter-weight-evap`, `tests/solidification/scatter-weight-solid` · feature

The scatter cloud places markers at a parcel's rate $\dot n_p/\mathrm{d}N_\mathrm{scat}$.

- **Count** (`scatter-weight`, `-evap`, `-solid`) — a parcel's marker count follows its residence
  time however often its steps are cut at faces or at phase events:
  $N = \lfloor\mathrm{frac}(ID\,\varphi) + \dot n_p t_\mathrm{exit}/\mathrm{d}N_\mathrm{scat}\rfloor$.
  25/25 on all three. A cut step counted twice gives 2–23 markers too many.
- **Placement and weight** (`scatter-placement`) — under KH-RT breakup (726 parcels): markers inside
  the steps, not piled at faces (44 of 38 017 near a face, bound 2.4 ‰); fractional $x$ uniform (KS
  $p = 0.48$); 726/726 counts; each parcel's $\sum w$ inside the bracket of $\int\dot n_p\,\mathrm{d}t$;
  $\sum w$ 0.019 % below the Eulerian moment.

---

## Plane crossings {#plane-crossings}

`tests/breakup/khrt-plane`, `khrt-exit-children`, `tests/infrastructure/plane-back` · audit

`[IGLOO-IO] plane-x` writes one record per parcel per plane crossed.

- **`khrt-plane`** — `khrt-e2e`'s run with four planes (mid-cell, on a face, mid-cell, the outlet):
  each parcel once per plane downstream of its birth, each breakup child's birth on its parent's path.
  792/792 records, the net flow within $1.26\cdot10^{-9}$ of the injected on every plane, 241/241
  births; the same on four ranks.
- **`plane-back`** — a parcel thrown against a body force turns back: two records per plane, +1 then
  −1, the flows cancelling. 150 records; without the backward branch every plane keeps the whole flow.
- **`khrt-exit-children`** — KH children shed on their parent's exit step, born past the outlet: the
  exit flows still sum to the injected one.
- **The size tool** `scripts/psd_plane.py` (`psd-plane-tool`) — mean diameters and quantiles against
  their closed forms: 34/34.
- **On freezing drops** — `solid-box`'s 13 planes around the nucleation; see
  [Solidification](solidification.md#solid-box).

---

## Output controls {#output-controls}

`tests/standard/out-*`, `tests/solidification/solid-box-dcell`, `tests/infrastructure/exit-census` · feature

| Case | Contract |
|---|---|
| `out-dcell3`, `out-dtime` | the trajectory row cadence `print-dcell` and the time limit `print-dtime` |
| `out-exit-row` | a trajectory ends at its exit, at either gas order and cadence |
| `solid-box-dcell` | `print-dcell` writes rows at crossings only, also when a nucleation ends a segment inside a cell |
| `out-off` | the trajectory and scatter outputs switched off |
| `exit-census` | every parcel whose integration stops leaves exactly one exit record |
| `timing-report` | `timers = on` prints the timing report |

---

## Exchange channels {#exchange-channels}

`tests/coupling/test_exchange.f90`, cases `exchange-track`, `exchange-absorb`, `exchange-remove`, `exchange-births`,
`exchange-birth-ids`, `exchange-nan-offer`, `exchange-absorb-ord2`, `exchange-absorb-ord2-off`, `exchange-remove-ord2` ·
feature (audit)

The driver calls IGLOO as a coupler does: `setup_static` once, then `reset_state` and `solve` per sweep, the
exchange calls in between ([Coupling with other solvers](../development/coupling.md)).

| Case | Deck | What it shows | Result |
| :--- | :--- | :--- | :--- |
| `exchange-track` | `burn-box` | the processed mass equals the net mass given the gas, cell by cell; it leaves at the gas velocity (the drops coast) and between the gas and the drops' temperatures; the gas's momentum is that of the mass it receives | exact; $5\cdot10^{-15}$ m/s |
| `exchange-absorb` | `drag-stokes` | an offer in 20 of 60 cells: nothing absorbed in sweep 1, 3 % over in sweep 2, 0.06 % in sweep 3, in all and in each of the 25 rows of cells; the absorbed mass carries the offer's velocity and energy per kg; the drops leave with the injected flow plus what they absorbed; clearing the offer gives sweep 1's run back bit for bit, and sweep 1's trajectory rows are those of the cleared sweep | $10^{-13}$; $10^{-9}$ on the books |
| `exchange-remove` | `drag-stokes` | a removal in 20 of 60 cells: nothing removed in sweep 1, 3 % under the request in sweep 2, 0.06 % in sweep 3, in all and in each row; every parcel leaves with sweep 1's velocity and temperature, the removed mass at the drops' velocity there; the drops leave with the injected flow less the mass removed; clearing the request gives sweep 1's run back bit for bit, and sweep 1's trajectory rows are those of the cleared sweep | exact; $10^{-9}$ on the books |
| `exchange-absorb-ord2` | `drag-stokes` | `exchange-absorb` at gas-order 2, the drops starting on faces of the dual cells: 3.2 % over in sweep 2, 0.06 % in sweep 3, in all and in each row | as `exchange-absorb` |
| `exchange-absorb-ord2-off` | `drag-stokes` | the same, the drops starting 0.3 of a cell off those faces | as `exchange-absorb` |
| `exchange-remove-ord2` | `drag-stokes` | `exchange-remove` at gas-order 2: 3.1 % under in sweep 2, 0.07 % in sweep 3, in all and in each row | as `exchange-remove` |
| `exchange-births` | `zero-group-line` | births refused for an injected line and without a diameter; two births of a 0-group line integrated as two parcels, IDs 1 and 2, each reaching the outlet with its mass flow; again in sweep 2; none after the clear | exact |
| `exchange-birth-ids` | `zero-group-line` | two births above an ID base, the largest ID 9 999 999, 10 000 000 or 100 000 000: the line's trajectory, scatter, exit, plane and snapshot files at 8 characters for the first, at 20 for the others, every row split on blanks into its columns; at 2 ranks the same files (`mpi-birth-ids`) | exact |
| `exchange-nan-offer` | `euler-at-rest` | a drop at rest absorbs an offer whose velocity is not a number at its first segment's end; the segment after it starts from a state that is not finite and is reverted with no residence: the Eulerian field stays finite, holding the first segment alone with no velocity | exact |


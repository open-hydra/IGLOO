# INFO — rest-stop (a parcel the drag stops in a gas at rest, e2e)

## Reference
Closed form, Stokes drag in a gas at rest: τ = ρ_p d²/(18 μ), v(t) = v₀ e^(−t/τ), the stop at y₀ + v₀ τ, the speed at
the solver's rest speed 10⁻⁸ m/s at t_r = τ ln(v₀/10⁻⁸ m/s). No external dataset.

## What it pins
A segment's time budget is 20 times the distance to the exit face over the speed, the estimate of a parcel at constant
speed. A parcel the drag stops is not one: entering a cell just before its stop, or left just above the rest speed, it
would carry the segment, and its exit record's time, that distance over a speed that is about to vanish. Where every
gas value of the cell is within the rest speed and no body force acts, the segment ends one relaxation time of the
current drag after the drag has brought the speed to the rest speed: τ_e (ln((|v| + |u|)/(10⁻⁸ − |u|)) + 1) after its
start, τ_e = 4 ρ_p d²/(3 μ C_d Re) (`src/lib/Lib_Integration.f90` `restTime`).

## Legs
251 database streams of 20 µm (ρ_p = 2950 kg/m³, μ = 1.8·10⁻⁵ Pa s: τ = 3.641975·10⁻³ s) from
(x₀, y₀, z₀) = (11.5925 mm, 10⁻⁷ m, 23.7 mm) along +y at v₀ = 0.50, 0.51, … 3.00 m/s, one run per leg; they stop
between y = 1.82 and 10.93 mm, across geometry and dual faces, some just before their stop.

| leg | box | gas order |
|---|---|---|
| o1-3d | `stuck-cell`'s (60 × 5 × 5 cells of 2.5 × 10 × 10 mm, the gas at rest): this case's own run | 1 |
| o2-3d | the same | 2 (mollify off) |
| o1-2d | planar, rows of 5 mm, the gas at rest (`make_box_case.py --no-inlet --nz 1 --ug 0 --ny 10`, written by `check.py`) | 1 |
| o2-2d | the same | 2 |

## Checks (`check.py`, per leg)
- **S1** the run exits 0 without the record guard's stop; one exit record per stream.
- **S2** every exit record at x₀, z₀ and y₀ + v₀ τ to 10⁻⁶ m (the record's digits).
- **S3** every exit time in t_r + [0, τ + 0.2 s + 10⁻⁶ s]. Under Stokes drag the segment in which the speed reaches
  the rest speed ends at most τ after t_r (it ends τ (ln(|v|/10⁻⁸) + 1) after its start, at t_r + τ); the stuck
  ending comes at the 11th segment in the cell without a crossing, at most 10 segments of 20 rest steps of 10⁻³ s
  later; 10⁻⁶ s covers the integration's error on the speed the bound starts from.

Measured: S2 within 5.0·10⁻⁷ m on every leg; S3 t − t_r = τ + 0.2 s to 5·10⁻¹⁰ s (the record's digits) for every
stream but five of o1-3d, which end 1.4·10⁻³ s earlier: the segment in which their speed reaches the rest speed is
shorter than the bound (20 d/|v| < τ (ln(|v|/10⁻⁸) + 1)) and ends before t_r + τ.

## RED
With the bound removed (the segment ends 20 d/|v| after its start), S3 fails on 246, 251, 251 and 251 of the 251
streams (o1-3d, o2-3d, o1-2d, o2-2d), the worst t − t_r 47.05, 28.14, 23.61 and 141.93 s (v₀ = 2.75, 1.38, 2.75 and
2.06 m/s: each crosses a face just before its stop); S1 and S2 hold.

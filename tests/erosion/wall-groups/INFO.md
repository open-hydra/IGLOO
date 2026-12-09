# INFO — erosion/wall-groups (the `wall-variables` groups of `OUTPUT/wall.tec` and the injection records, e2e)

## Reference
No literature value: every number follows from its definition and the inputs.

## Model
`[IGLOO-IO] wall-variables = mech thermo adim` keeps, per wall face cell and material, the sum of `ṁ_p q_p` over the parcels
that leave through the cell (`ṁ_p = ṅ_p m_p`), for each value `q` of the groups asked for, beside the sum of `ṁ_p`.
`OUTPUT/wall.tec` holds `g-<mat>` = Σ ṁ_p / A_f and, per value, Σ ṁ_p q_p / Σ ṁ_p (0 where no parcel arrived):

- `mech`: `v` = |u_p| where the last step crosses the face, `vn` = |u_p · n|, `alpha` = asin(vn/v) [deg], `d`;
- `thermo`: `T`;
- `adim`: `We` = ρ_p vn² d/σ, `Oh` = μ_p/√(ρ_p σ d), `Re` = ρ_p vn d/μ_p, `St` = ρ_p vn d/(9 μ_g).

With `[IGLOO-Erosion]` the file starts with `er-<mat>`, `g-<mat>`, `rdot` and the groups follow. With neither, no
wall sum is kept and no file is written.

`OUTPUT/injection-<mat>.dat` (`out-injection`, on by default) holds one record per injected parcel, one zone per
group: `X Y Z U V W T d_p m_p mdot npdot ID` as the parcel enters the domain.

## Fixture
`wall-flux`'s `INPUT/` (symlinked) and its five assigned NoDrag/NoHeat streams: streams 1 and 2 hit the wall in cell
(2,2) with flows 1:2, speeds 10 and 10.0065 m/s and angles 90° and 87.93°, stream 3 in (3,3), stream 4 in (1,3),
stream 5 leaves through a side face. `[IGLOO-Phase] sigma = 0.6 0.3`, `mu-liq = 0.004 0.002`; ρ_A = 2950, ρ_B = 1000
(`two-mat`'s table); μ_g = 1.8e-5 Pa s (`make_box_case.py`).

## Gates (`check.py`)
| Gate | Checks | Tolerance (measured) |
|---|---|---|
| G0 | normal end; the log's `wall file: 1 block face(s)` and `wall file groups: mech thermo adim` | — |
| G1 | variables `x y z g-A g-B`, then `v vn alpha d T We Oh Re St` each for A and B; one zone `B1F2`, cell-centred | — |
| G2 | `g-<mat>` per cell = the straight-line flux | 1e-9 (4.4e-16) |
| G3, G4, G5 | each group value per cell and material = the flow-weighted mean of the streams that hit it; 0 elsewhere | 1e-9 (0; 0; 2.1e-16) |
| G6 | `injection-<mat>.dat`: groups × 5 records, the `[IGLOO-BC]` position, velocity, temperature, diameter, flow; m_p = π/6 ρ d³, npdot = mdot/m_p; the stream's ID | 2e-6, the prints (2.2e-9) |
| G7 | `ref-erosion/` (plus `[IGLOO-Erosion] model = none none`): `er-A er-B g-A g-B rdot`, then the same groups, the same values | 1e-12 (the order of the sums under OpenMP) |
| G8 | `ref-plain/` (no `wall-variables`, `out-injection = off`): no `wall.tec`, no injection file, the same exit records | exact |

## RED (measured: the tree rebuilt with the change, the case run as ctest runs it)
| change | result |
|---|---|
| `alpha` taken from the normal (acos) and `We` on the speed, not its normal component | G3 worst 0.98, G5 worst 2.8e-2 |

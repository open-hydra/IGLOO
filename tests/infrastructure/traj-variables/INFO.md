# INFO — infrastructure/traj-variables (the column groups of the trajectory, scatter and snapshot rows, e2e)

## Reference
No literature value: an output contract. Every number is checked against its definition on the row's own state.

## Model
`[IGLOO-IO] traj-variables` chooses, by groups, the columns of `trajectories-<mat>.dat`, `scatter-<mat>.dat` and
`snapshot-<mat>.dat`. `X Y Z`, `d_p`, `m_p`, `ID` are always there; `mech` adds `U V W`, `thermo` adds `T` (and a P2T
material's `T_s`), `adim` adds at the row's end `St` = ρ_p d² |u_g|/(18 μ_g L) (L = `stokes-length`, else the shortest
edge of the parcel's cell), `Re_p` = ρ_g s d/μ_g, `Ma_p` = s/√(γ R T_g), `Nu` of the heat law (with `thermo`), and for
a material with a breakup model `We` = ρ_g s² d/σ and `Oh` = μ_p/√(ρ_p σ d); s = |u_g − u_p|. Absent, the key is
`mech thermo`: the rows as they were.

## Fixture
`breakup/tab-e2e`'s `INPUT/` (symlinked): the uniform-gas box (ρ_g 1.2, u_g 50 m/s, T_g 300 K, μ_g 1.8e-5, k_g 0.026,
γ 1.4, R 287), one TAB material (ρ_p 1000, σ 0.072, μ_l 1e-3), Schiller-Naumann, Ranz-Marshall (Pr = 0.6954).
`traj-variables = all`, `stokes-length = 0.01`, `out-time = on`, `time-end = 0.01` (every parcel stops inside: 25
snapshot rows).

## Gates (`check.py`)
| Gate | Checks | Tolerance (measured) |
|---|---|---|
| T0 | normal end | — |
| T1 | the three headers: `X Y Z U V W T d_p m_p ID`, `time` (trajectories, snapshot), `St Re_p Ma_p Nu We Oh`, `weight` (scatter) | — |
| T2 | the six numbers of every row (2637 trajectory, 25 snapshot, 1072 scatter) from the row's `U V W`, `d_p` and the gas | 2e-5, the E13.6 prints (7.4e-6) |
| T3 | `ref-default/` (the key and `stokes-length` absent): the default headers; each file = this run's bytes without the adim columns | exact |
| T4 | `ref-none/` (`traj-variables = none`): `X Y Z d_p m_p ID` and the time or weight, the same values | exact |
| T5 | `ref-cell/` (`traj-variables = adim`, no `stokes-length`): no `U V W T`, no `Nu`, `We Oh` kept; St = 4 × this run's on every row (0.01 m over the 0.0025 m edge) | 2e-5 (6.3e-6) |

## RED (measured: the tree rebuilt with the change, the case run as ctest runs it)
| change | result |
|---|---|
| `Ma_p` on the gas speed and `We` on the particle's density | T2 worst 8.3e2 in the three files |
| `stokes-length` registered with a default that is not a number | every run stops at start-up (exit 59) |

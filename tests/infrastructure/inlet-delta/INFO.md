# inlet-delta — the inlets 411 and 413 (an injection length in place of kV)

**Purpose.** A 411 inlet is a 401 and a 413 inlet a 403 whose payload field 2 is an injection length δ [m] in
place of the speed factor kV: each parcel starts at the speed ratio K = v/U that a particle of its own diameter,
released at rest, reaches over δ in the gas of its injection cell under the run's drag law, U the gas speed of that
cell (`initializePart`, `obj_particles.f90`; the march `injectionSpeedRatio`, `Lib_Drag.f90`). Every other field,
the mass flow and the direction are the 401's and the 403's. This case runs the five codes side by side on one
inlet and holds the injection speed to the Stokes closed form.

**Fixture** (`python3 make_fixture.py`, `bc.txt` committed; `solfile.tec` is `drag-stokes`'s, symlinked;
`phase.txt` and `properties.dat` from `common/`): `drag-stokes`'s box and gas (uniform, u_g = 10 m/s along +x,
T_g = 600 K, μ = 1.8e-5 Pa s, `drag = Stokes`) with its 25 inlet records written by row: j = 1 411 (`drag-stokes`'s
401 payload, field 2 δ = 1.0e-3 m), j = 2 401 (kV = 0.1), j = 3–4 413 (gp = 2.0 kg/(m² s), Tp = 350 K, δ = 2.0e-4
and 2.0e-3 m), j = 5 403 (gp = 2.0, kV = 0.5, Tp = 350 K); δ written ES24.16 as ATLAS writes its fields; direction
`normal` (the gas direction), r_p = 5.945e-6 m, ρ_p = 2950 kg/m³, Dirac; `ds = 10` cm gives one parcel per cell.
`input.ini` is `drag-stokes`'s with `out-time = on`.

**Oracle.** Stokes drag, dv/dt = (u_g − v)/τ, τ = ρ_p d²/(18 μ) = 1.2872e-3 s, from rest over δ:
−ln(1 − K) − K = δ/(u_g τ), solved by bisection in `check.py` (independent of the solver's march in
W = −ln(1 − v/u_g)). K = 0.344180, 0.166080 and 0.459049 for δ = 1.0e-3, 2.0e-4 and 2.0e-3 m.

**Gates** (`check.py`).
- D1 each parcel's first row: u = K u_g on the 411/413 rows (3.441801, 1.660799, 4.590494 m/s), kV u_g on the
  401/403 rows (1 and 5 m/s), v = w = 0, T = 600 K (411/401, kT = 1) or 350 K (413/403), x = 0; to the F12.6
  print plus 1e-7 m/s for the march (its quadrature and bisection error is ~1e-9 of u_g). Measured worst
  |u − u₀| = 3.3e-7 m/s.
- D2 `drag-stokes`'s Stokes closed form x(u), anchored at each parcel's first row, with its tolerance; v = w = 0
  on every row. Measured worst 0.016 of the tolerance.
- D3 25 exits, every one at x = 0.15; the exit mass flow of rows 1–2 (411 and 401: krho/(1 − krho_tot) times the
  cell's gas flow) one value, that of rows 3–5 (413 and 403) gp·A = 2.0e-4 kg/s, to the E13.6 print.
- D4 the run log carries the setup line `[IGLOO] injection length delta (codes 411/413) on 15 inlet cells: ...`
  once and no line of parcels given the ratio 1 for a gas speed of 0 or not finite.

**RED.**
- A solver that reads 411/413 as 401/403 and keeps field 2 as kV: the 15 parcels of rows 1, 3 and 4 start at
  0.01, 0.002 and 0.02 m/s (field 2 times u_g); D1 fails on 15 of 25 parcels.
- A solver without 411/413: the reader takes the first 411 payload line as a record header and stops at setup
  (`bad BC cell line: record 2, bcdef = 411`, then
  `IGLOO: bc.txt line is not six integers with a 3-digit code (legacy schema?)`), exit 1 under gfortran.

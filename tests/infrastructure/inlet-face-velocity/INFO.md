# inlet-face-velocity — a 401/411 parcel starts from the gas velocity of the face

**Purpose.** The reference gas velocity of a 401 or 411 inlet, the one kV (401) or the speed ratio over δ (411)
multiplies and whose direction the `normal` token takes, is the gas velocity of the inlet face, `cell%uGasFace`
(`initializePart`, `obj_particles.f90`): a coupler sets it every sweep (hydra-MI2: the face state of MOSE's inflow
flux); standalone it is the face value of the least-squares extrapolation that gives the gas mass flow `mdotGas`
(`initMdotGas`, `obj_block.f90`). A 402, 403 or 413 inlet keeps the gas velocity of its injection cell. This case
puts the two apart: a gas whose face value differs from the cell's in size and in direction.

**Fixture** (`python3 make_fixture.py`, `solfile.tec` and `bc.txt` committed; `phase.txt` and `properties.dat` from
`common/`): `drag-stokes`'s box (`tools/make_box_case.py --ug 8`) with the gas u = 8 + 100 x m/s at the cell centres,
v = 3 m/s, w = 0, the rest uniform (ρ = 1.2 kg/m³, T = 600 K, μ = 1.8e-5 Pa s, `drag = Stokes`). The extrapolation is
exact for a field linear in x: u_face = (8, 3, 0) m/s on the inlet x = 0, against (8.125, 3, 0) m/s in the injection
cell (centre x = 1.25 mm). Inlet rows j = 1–5 (every k), `drag-stokes`'s 401 payload unless said: 401 kV = 0.5
`normal`; 401 kV = 0.5 at α = 0.3 rad, β = 0; 411 δ = 1e-3 m `normal`; 411 δ = 5e-3 m `normal`; 403 gp = 2.0 kg/(m² s),
kV = 0.5, Tp = 600 K, `normal`. r_p = 5.945e-6 m, ρ_p = 2950 kg/m³, Dirac; `ds = 10` cm gives one parcel per cell.

**Oracle.** On the reference velocity u_ref (u_face on 401/411, u_cell on 403) and U = |u_ref|: 401 `normal` kV u_ref;
401 with angles kV U (cos α cos β, sin α cos β, sin β); 411 K u_ref with K from the Stokes closed form
−ln(1 − K) − K = δ/(U τ), τ = ρ_p d²/(18 μ) (bisection in `check.py`); 403 kV u_cell.

**Gates** (`check.py`).
- F1 each parcel's first row: (u, v, w) of its row's oracle, T = 600 K, x = 0, to the F12.6 print plus 1e-7 m/s.
- F2 25 exits; the parcels of rows 1–4 carry krho' |mdotGas|, mdotGas = ρ U0 A (the 401 mass flow, unchanged), and
  those of row 5 gp A = 2.0e-4 kg/s, to the E13.6 print.
- F3 the setup line `[IGLOO] injection length delta (codes 411/413) on 10 inlet cells` once and no line of parcels
  given the ratio 1.

**RED.** A solver whose 401/411 reference is the gas velocity of the injection cell: rows 1–4 start from
(8.125, 3, 0) m/s (row 1 at (4.0625, 1.5, 0) m/s), F1 fails on 20 of 25 parcels.

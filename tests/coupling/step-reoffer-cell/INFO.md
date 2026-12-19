# step-reoffer-cell

An offer inside a step (`next_step` after a stage) rates each parcel at its stage state, on the gas of the cell that
state lies in, and the parcel loads that cell: the offer is the closed form of the stage states' cells. The deck is a
planar 2-D box at rest at 600 K generated at run time (`../../tools/make_box_case.py --ug 0 --no-inlet --nz 1`:
60 × 5 cells of 2.5 mm × 1 cm) whose viscosity varies by column, μ = 1.8e-5 (0.5 + 0.1 i) Pa s in column
i = 0 … 59. Parcels of 30 µm, Stokes drag, NoHeat (`../step-books-ord2/input.ini` with the leg's gas order), N 1e4
each, start at x0 = 10.137 cells, y = 0.0237 m; `stepdrive reoffer 3 1e-3 1` takes one step of three stages at
dt = 1e-3 s and offers again after its first stage, whose state is x1 = x0 + dt v0.

Under Stokes drag a parcel's rate a = 18 μ/(ρ_p d²) does not depend on its slip, so the offer is closed:
r1 / max_c (a_c + Σ_j D_cj M_j a_j / (ρ V)), a_j from the viscosity of the cell that holds the parcel
(`../../tools/step_bound.py`'s bound; gas order 1: D the parcel's own cell, gas order 2: its dual cell's cells, a
quarter each). The step's first offer takes x0, the offer inside the step x1; each equals its closed form to 1e-12
(measured ≤ 1.6e-15).

| leg | v0 [m/s] | x1 |
| :--- | :--- | :--- |
| S0 | 0.5 | in the start cell (a control) |
| S1 | 2.5 | one face along +x |
| S4 | 10 | four faces along +x: a larger viscosity, a shorter step |
| U2 | −5 | two faces along −x: a smaller viscosity, a longer step |
| P3 | 0 and 7.5 | two parcels from x0: one stays, one three faces along +x, each loading its own cell |

each at gas order 1 and 2. The first offers and S0 check the step-start offer and the oracle.

The drag time `relaxation_time` returns, before the step and after its first stage (`stepdrive midrates 3 1e-3`,
which prints both offers and both drag times): legs T-S0, T-S1, T-S4 and T-U2 as S0 … U2, gas order 1 and 2,
against ρ_p d² / (18 μ) of the cell holding x0, then x1, to 1e-13 (some ten roundings of 1.1e-16 and the
viscosity's 16 printed digits; measured ≤ 4.0e-16).

Past a symmetry plane (`midrates`, gas order 1, Schiller-Naumann, NoHeat): the same box with its face y = 0 a
symmetry plane (`--sym-face 3`), the viscosity by row, 1.8e-5 (1 + 0.5 j) Pa s in row j, the gas velocity
(0, −15, 0) in row 0 and (0, 5, 0) above; one parcel (N 1e3) at x0 = 10.137 cells moving with row 0's gas,
v0 = (0, −15, 0), so that its first stage leaves the velocity as it is. A stage state past the plane is rated at
its mirror image, (x1, −y1) moving with (0, 15, 0), on the gas of the cell holding the image:
a = 0.75 C_D(Re) Re μ / (ρ_p d²), Re = ρ |u_g − v| d / μ; the drag time 1/a to 1e-13 (measured ≤ 3.0e-16), the
offer r1 / (F a (1 + M / (ρ V))) to 1e-7, F the drag factor's table at Re (`../../tools/step_bound.py`, as
`../step-offer-drag`; measured 3.0e-10).

| leg | y0 [mm], dt [s] | x1 |
| :--- | :--- | :--- |
| M-C0 | 8.7, 2e-4 | in row 0, no plane (a control) |
| M-V0 | 8.7, 1e-3 | past the plane, its image in row 0: slip 30 m/s (0 without the velocity's mirror) |
| M-C1 | 3, 1e-3 | past the plane, its image in row 1: slip 10 m/s (20 without the velocity's mirror, 0 at the crossing point in row 0) |

RED:

- The offer inside a step rated on the gas of the step-start cell and summed there: S1, S4, U2 and P3 fail at
  both gas orders, the offer 1.0667, 1.2667 and 0.8667 times the closed form on S1, S4 and U2, and 0.9856 (gas
  order 1) and 1.1268 (gas order 2) on P3; S0 and every first offer pass.
- The drag time inside a step taken on the gas of the step-start cell: T-S1, T-S4 and T-U2 fail at both gas
  orders, 1.0667, 1.2667 and 0.8667 times the closed form; T-S0 and the drag times before the step pass.
- No mirror in the stage lookup (a symmetry plane taken as any other face: the crossing point in the boundary
  cell): M-V0 and M-C1 fail, the drag time 3.4985 and 2.8335 times the closed form, the offer 5.2183 and 3.7516
  times; M-C0 passes.
- The image's cell with the unmirrored velocity: M-V0 fails as above, M-C1 with 0.7770 (drag time) and 0.7323
  (offer); M-C0 passes.

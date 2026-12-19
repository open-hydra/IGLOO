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
| B2 | −5 | two faces along −x: a smaller viscosity, a longer step |
| P3 | 0 and 7.5 | two parcels from x0: one stays, one three faces along +x, each loading its own cell |

each at gas order 1 and 2. The first offers and S0 check the step-start offer and the oracle.

The drag time `relaxation_time` returns, before the step and after its first stage (`stepdrive midrates 3 1e-3`,
which prints both offers and both drag times): legs T-S0, T-S1, T-S4 and T-B2 as S0 … B2, gas order 1 and 2,
against ρ_p d² / (18 μ) of the cell holding x0, then x1, to 1e-13 (some ten roundings of 1.1e-16 and the
viscosity's 16 printed digits; measured ≤ 4.0e-16).

RED:

- The offer inside a step rated on the gas of the step-start cell and summed there: S1, S4, B2 and P3 fail at
  both gas orders, the offer 1.0667, 1.2667 and 0.8667 times the closed form on S1, S4 and B2, and 0.9856 (gas
  order 1) and 1.1268 (gas order 2) on P3; S0 and every first offer pass.
- The drag time inside a step taken on the gas of the step-start cell: T-S1, T-S4 and T-B2 fail at both gas
  orders, 1.0667, 1.2667 and 0.8667 times the closed form; T-S0 and the drag times before the step pass.

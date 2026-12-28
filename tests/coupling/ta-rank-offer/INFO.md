# ta-rank-offer

The step offer of a time-accurate run in block mode, against the one-rank run of the same mesh, at 1 thread with a
fixed step: the offer reads maxima and sums over every parcel, and the parcel that sets a maximum is not on the rank
of the cell that binds the offer. The run is `tools/ta_rank.py`'s: its docstring gives the comparison rules.

Deck: `tools/make_box_case.py --blocks 2 --no-inlet --gradient 1000` (a 0.15 × 0.05 × 0.05 m box, 60 × 5 × 5 cells,
gas at 10 m/s along +x, 600 K + 1000 K/m x), two blocks joined by a 101 face at x = 0.075 m, map 0,1;
`coupling/step-events-e1`'s `input.ini` with Henderson's drag (its factor depends on the parcels' largest Re, Ma and
Tp/Tg) and Ranz-Marshall's heat, gas order 1; `pop.txt`: a 5 µm parcel at x = 31.3 mm (block 1, rank 0) at the gas
velocity and a 0.2 mm parcel at x = 113.7 mm (block 2, rank 1) at 210 m/s and 15000 K. `stepdrive --bookabs
--deposits run 2 2e-6 10`. The 4-block twin (rank faces at x = 0.0375, 0.075, 0.1125 m) runs at 1 rank and at 4.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| pop | the population file after the last step and the exit records | the 1-rank run | every word exact |
| books | each step's parcel totals | the 1-rank run | `2 γ(n_p − 1) A / (1 − γ(n_p − 1))` (as `ta-rank-101`) |
| offer | each step's offer | the 1-rank run | `2 γ(m) / (1 − γ(m))`, `m = n_p + 2` |
| TAU | the largest drag time (`relaxation_time`), one line after the last step | the 1-rank run | exact |
| src | every stage's deposits and the last stage's source cells | the 1-rank run | the summation bound of each cell's deposits |
| X | 1-rank runs of each parcel alone: the offer with both is shorter than with either alone; TAU with both is the fast parcel's alone and exceeds the small one's | — | strict |
| T | a 0.15 µm parcel at 1090 m/s at x = 31.3 mm (rank 0: the largest Re and Ma, the binding cell) and the 0.2 mm parcel at 15000 K at the gas velocity at x = 113.7 mm (rank 1: the largest Tp/Tg), 10 steps of 1e-8 s at 1 rank and at 2: every step's offer and TAU as text; non-vacuity: the 1-rank offer with the fast parcel alone differs | the 1-rank run | exact |

Measured: the 2- and 4-rank offers and books equal the 1-rank values (worst 0.000 of the bound), TAU
7.4631231453011369E-003 on every rank count. X, step 1: offer 2.088490e-05 s with both parcels, 4.115348e-05 s with
the small one alone, 1.334026e-04 s with the fast one alone; TAU 7.463123e-03 s with both and with the fast one
alone, 2.276234e-04 s with the small one alone. The binding cell is rank 0's; its drag factor comes from rank 1's
parcel.

Measured, T: step 1's offer 1.642001e-08 s at 1 and 2 ranks (10 of 10 steps and TAU equal as text), 2.318880e-08 s
with the fast parcel alone (0.412 relative).

RED (each a build of its own): the maxima of Re, Ma and Tp/Tg not reduced over the ranks: every step's offer differs
by 0.97 relative; the Re maximum alone not reduced: by 0.8822; the Ma maximum alone: by 0.03606; the Tp/Tg maximum
alone: T's 2-rank offer 2.3188798357779125E-008 s against the 1-rank 1.6420012619686668E-008 s (on the main deck it
moves nothing); the largest drag time not reduced: rank 0 prints its own, 2.2762341412948395E-004.

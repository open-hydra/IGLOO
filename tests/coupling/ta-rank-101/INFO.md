# ta-rank-101

The time-accurate step in block mode (an owner map, one rank per block group) against the one-rank run of the same
mesh, at 1 thread with a fixed step. The run is `tools/ta_rank.py`'s: its docstring gives the comparison rules.

Deck: `tools/make_box_case.py` `--blocks 2 --no-inlet --gradient 1000` (a 0.15 × 0.05 × 0.05 m box, 60 × 5 × 5 cells, gas at 10 m/s along +x,
600 K + 1000 K/m x), two blocks joined by a 101 face at x = 0.075 m, map 0,1; `coupling/step-events-e1`'s `input.ini` with Stokes drag and Stokes heat, gas order
1; `pop.txt`: seven parcels of 20 µm, five at 10 m/s along +x (the gas velocity), one at −10 m/s, one at (5, 3, 0) m/s, three of them within 15.5 mm of the rank face. `stepdrive --bookabs --deposits run 2 1e-4 20` (2 stages, 20
steps of 1e-4 s). The 4-block twin (`--blocks 4`, rank faces at x = 0.0375, 0.075, 0.1125 m) runs at 1 rank and
at 4 (map 0,1,2,3).

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| pop | the population file after the last step (live slots by material, group, ID; `lastID`) and the exit records | the 1-rank run | every word exact |
| books | each step's parcel totals (mass, momentum, energy) | the 1-rank run | `2 γ(n_p − 1) A / (1 − γ(n_p − 1))`, `A` the sum of magnitudes, `n_p` the live parcels, `γ(k) = k u / (1 − k u)`, `u = 2⁻⁵³` |
| offer | each step's offer | the 1-rank run | `2 γ(m) / (1 − γ(m))`, `m = n_p + 2` (order 1), `n_p + 19` (order 2) |
| src | every stage's deposits and the last stage's source cells (`tools/deposit_check.py`) | the 1-rank run | the summation bound of each cell's deposits |
| order | the multi-rank run's exit records: step after step, each step's by parcel ID | the merge's order in block mode | exact |
| witness | the last hand-over line: `h = a + b + c`, `c = 0`, `a + b ≥ N_x`, `N_x > 0` | the parcels whose end block has another owner than their start block | exact |

Non-vacuity, on every multi-rank run: on each side of every rank face a cell received a deposit, and a parcel that
crossed the face still exchanges heat with the gas (its temperature differs from its cell's by more than 1e-3 K).

Crossings, each against one rank by the rules above:

| leg | deck | what it crosses |
| :--- | :--- | :--- |
| F | the 4-block twin at 4 ranks, 3 stages a step, the deck's parcels and one at 1000 m/s from x = 12.3 mm | two rank faces in one step: by the stage rule its first step's stages are rated on ranks 0, 1 and 2 (with 2 stages it goes from rank 0 to rank 2 at the step's end); 13 hand-overs, 9 at stages, 4 at step ends |
| N | the 2-block deck at 3 ranks, map 0,2 | a rank that owns no block |
| E | the 2-block deck with a symmetry plane at y = 0 (`--sym-face 3`), one parcel 0.5 mm before the rank face and 0.4 mm above the plane at (10, −10, 0) m/s | the reflection at x = 74.9 mm, the rank face's edge, in the step that hands it over at a stage; no exit |

RED (each a build of its own): `keepOwned` removed from set-up: every rank keeps every parcel, and the offer stops on
the first parcel of another rank's block, `time-accurate offer: parcel 3 rated on rank 0 in block 2 of rank 1`; the
hand-over at a stage skipped: the stage stops, `Shared_Step_Stage: parcel 3 rated in block 1 of another rank at stage
2`; the sender keeping the parcel it handed: the same stop; one rank giving a step 0.1 % shorter: `Shared_Step_Begin:
the ranks gave different steps, from 9.9900000000000002E-005 to 1.0000000000000000E-004`; the hand-over count
dropped: no witness line. This deck hands every crossing at a
stage: skipping the end-of-step hand-over changes nothing here; `ta-rank-two-faces` (4 ranks) and `ta-rank-wall`
(leg E3) fail on it.

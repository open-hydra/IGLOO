# ta-rank-101-ord2

The time-accurate step in block mode (an owner map, one rank per block group) against the one-rank run of the same
mesh, at 1 thread with a fixed step. The run is `tools/ta_rank.py`'s: its docstring gives the comparison rules.

Deck: `tools/make_box_case.py` `--blocks 2 --no-inlet --gradient 1000` (a 0.15 × 0.05 × 0.05 m box, 60 × 5 × 5 cells, gas at 10 m/s along +x,
600 K + 1000 K/m x), two blocks joined by a 101 face at x = 0.075 m, map 0,1; `coupling/step-events-e1`'s `input.ini` with Stokes drag and Stokes heat, gas order
2; `pop.txt`: seven parcels of 20 µm, five at 10 m/s along +x (the gas velocity), one at −10 m/s, one at (5, 3, 0) m/s, three of them within 15.5 mm of the rank face. `stepdrive --bookabs --deposits run 2 1e-4 20` (2 stages, 20
steps of 1e-4 s). The 4-block twin (`--blocks 4`, rank faces at x = 0.0375, 0.075, 0.1125 m) runs at 1 rank and
at 4 (map 0,1,2,3).
At gas order 2 the multi-rank runs read the gas from `INPUT/solfile.tec` and hand every rank face's two partner layers (`stepdrive --gas`); the deposits go through the dual cells. This deck also prints one `SRCRANK` line per stage (`--source-ranks`): every rank's own source field equals rank 0's bit for bit (`d = 0`).

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| pop | the population file after the last step (live slots by material, group, ID; `lastID`) and the exit records | the 1-rank run | every word exact |
| books | each step's parcel totals (mass, momentum, energy) | the 1-rank run | `2 γ(n_p − 1) A / (1 − γ(n_p − 1))`, `A` the sum of magnitudes, `n_p` the live parcels, `γ(k) = k u / (1 − k u)`, `u = 2⁻⁵³` |
| offer | each step's offer | the 1-rank run | `2 γ(m) / (1 − γ(m))`, `m = n_p + 2` (order 1), `n_p + 19` (order 2) |
| src | every stage's deposits and the last stage's source cells (`tools/deposit_check.py`) | the 1-rank run | the summation bound of each cell's deposits |
| witness | the last hand-over line: `h = a + b + c`, `c = 0`, `a + b ≥ N_x`, `N_x > 0` | the parcels whose end block has another owner than their start block | exact |

Non-vacuity, on every multi-rank run: on each side of every rank face a cell received a deposit, and a parcel that
crossed the face still exchanges heat with the gas (its temperature differs from its cell's by more than 1e-3 K).

RED: `hand_over(HO_EVENTS)` skipped: a parcel ended in the other rank's block is rated there on zero gas (the run stops on a non-finite rate, or the population differs); `keepOwned` removed from set-up: every rank integrates every parcel (the population and the books differ); the hand-over count dropped: no witness line, or one below the crossings; the source finalized on rank 0 only: `d > 0` on the `SRCRANK` lines.

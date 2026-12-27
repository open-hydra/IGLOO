# ta-rank-201-ord2

The time-accurate step in block mode (an owner map, one rank per block group) against the one-rank run of the same
mesh, at 1 thread with a fixed step. The run is `tools/ta_rank.py`'s: its docstring gives the comparison rules.

Deck: `tools/make_box_case.py` `--blocks 2 --no-inlet --gradient 1000 --periodic-x` (a 0.15 × 0.05 × 0.05 m box, 60 × 5 × 5 cells, gas at 10 m/s along +x,
600 K + 1000 K/m x), two blocks, the faces x = 0 and x = Lx joined by 201 records (periodic along x), map 0,1; `coupling/step-events-e1`'s `input.ini` with Stokes drag and Stokes heat, gas order
2; `pop.txt`: five parcels of 20 µm at 10 m/s along +x (the gas velocity), two within 7 mm of x = Lx: in the run's 2 ms they move 20 mm and wrap to block 1 (rank 0). `stepdrive --bookabs --deposits run 2 1e-4 20` (2 stages, 20
steps of 1e-4 s). The 4-block twin (`--blocks 4`, rank faces at x = 0.0375, 0.075, 0.1125 m) runs at 1 rank and
at 4 (map 0,1,2,3).
At gas order 2 each rank fills the ghost ring of its blocks with the values the owner of the block across each rank face computes (the driver writes nothing of another rank's block); the deposits go through the dual cells.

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

RED: the plants of `ta-rank-201` were run on the gas-order-1 deck.

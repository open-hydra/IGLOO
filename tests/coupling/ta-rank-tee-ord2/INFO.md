# ta-rank-tee-ord2

The time-accurate step in block mode at gas order 2 where one face meets the blocks of two other ranks, against the
one-rank run of the same mesh, at 1 thread with a fixed step. The comparison rules are `tools/ta_rank.py`'s.

Deck: `tools/block_run.lattice_deck`'s tee: block 1 (4 × 8 × 4 cells of 0.01 m) has blocks 2 (rows 1–3) and 3 (rows
4–8) behind its face 2, blocks 2 and 3 meet at y = 0.03 m; a gas that differs in every cell (`lattice_gas`: U = 10 + 3 t, V = 1.5 s, W = 0.5 t m/s, T = 600 + 1000 x + 2000 y²
+ 50 t K, s and t two sines of the cell centre); `coupling/step-events-e1`'s `input.ini` with Stokes drag and Stokes heat, gas order 2;
`pop.txt`: six parcels of 20 µm at 400 K, across the faces 1|2, 1|3, 2|3 and 3|2, one through 1|2 then 2|3, one
from block 2 back into block 1. `stepdrive --bookabs --deposits --poison --gas-stage 0.01 run 2 1e-4 20`: the gas of
every block another rank owns set to 1e30 after set-up (no rank reads it), and before the k-th stage of the run the
x-velocity of every owned cell set to its set-up value times 1 + 0.01 (k − 1), so the gas, and the ghost ring the
stages fill from it, differ between the two stages of a step and between steps. Legs: 1 rank, 3 ranks (map 0,1,2:
one block each) and 2 ranks (map 0,1,1), each multi-rank leg against the 1-rank leg.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| pop | the population file after the last step and the exit records | the 1-rank run | every word exact |
| books | each step's parcel totals (mass, momentum, energy) | the 1-rank run | `2 γ(n_p − 1) A / (1 − γ(n_p − 1))` |
| offer | each step's offer | the 1-rank run | `2 γ(n_p + 19) / (1 − γ(n_p + 19))` |
| src | every stage's deposits and the last stage's source cells (`tools/deposit_check.py`) | the 1-rank run | the summation bound of each cell's deposits |
| order | the multi-rank run's exit records | the merge's order in block mode | exact |
| witness | the last hand-over line: `h = a + b + c`, `c = 0`, `a + b ≥ N_x`, `N_x > 0` | the parcels whose end block has another owner than their start block | exact |

Non-vacuity, on every multi-rank run: on each side of every face between two ranks (1|2, 1|3 and, at 3 ranks, 2|3) a
cell received a deposit, and a parcel that crossed the face exchanges heat with the gas.

RED: the exchange skipped at a step's second stage (the values received at the stage before used again): `pop`.

# ta-rank-two-faces

The time-accurate step in block mode (an owner map, one rank per block group) against the one-rank run of the same
mesh, at 1 thread with a fixed step. The run is `tools/ta_rank.py`'s: its docstring gives the comparison rules.

Deck: `tools/make_box_case.py` `--blocks 3 --no-inlet --gradient 1000` (a 0.15 × 0.05 × 0.05 m box, 60 × 5 × 5 cells, gas at 10 m/s along +x,
600 K + 1000 K/m x), three blocks with rank faces at x = 0.05 and 0.1 m, map 0,1,0 (rank 0 owns blocks 1 and 3); `coupling/step-events-e1`'s `input.ini` with Stokes drag and Stokes heat, gas order
1; `pop.txt`: four parcels of 200 µm at 10 m/s along +x (the gas velocity), from x = 3.1 to 48.8 mm: in a step of 6 ms they move 60 mm, and the two starting at 44.3 and 48.8 mm pass both rank faces and end in block 3. Their second stage is rated in
block 1 at the first face: a stage state is looked up in the partner block of one joint only, so these two are never
handed over under the map 0,1,0 (block 3 is rank 0's too). `stepdrive --bookabs --deposits run 2 6e-3 2` (2 stages, 2
steps of 6e-3 s). The 4-block twin (`--blocks 4`, rank faces at x = 0.0375, 0.075, 0.1125 m) runs at 1 rank and
at 4 (map 0,1,2,3).

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| pop | the population file after the last step (live slots by material, group, ID; `lastID`) and the exit records | the 1-rank run | every word exact |
| books | each step's parcel totals (mass, momentum, energy) | the 1-rank run | `2 γ(n_p − 1) A / (1 − γ(n_p − 1))`, `A` the sum of magnitudes, `n_p` the live parcels, `γ(k) = k u / (1 − k u)`, `u = 2⁻⁵³` |
| offer | each step's offer | the 1-rank run | `2 γ(m) / (1 − γ(m))`, `m = n_p + 2` (order 1), `n_p + 19` (order 2) |
| src | every stage's deposits and the last stage's source cells (`tools/deposit_check.py`) | the 1-rank run | the summation bound of each cell's deposits |
| order | the multi-rank run's exit records: step after step, each step's by parcel ID | the merge's order in block mode | exact |
| witness | the last hand-over line: `h = a + b + c`, `c = 0` | the parcels whose end block has another owner than their start block | exact |

Non-vacuity, on every multi-rank run: on each side of every rank face a cell received a deposit, and a parcel that
crossed the face still exchanges heat with the gas (its temperature differs from its cell's by more than 1e-3 K).

Leg M: the 3-block deck at 3 ranks (map 0,1,2) against 1 rank by the same rules; the two parcels end on rank 2,
carried by the end-of-step hand-over (at least 2 at step ends).

RED: the end-of-step hand-over skipped: the 4-rank and the 3-rank runs stop in the offer, `parcel 2 rated on rank 0 in
block 3 of rank 2` (the 3-rank run: parcel 3), and M counts no hand-over at a step's end.

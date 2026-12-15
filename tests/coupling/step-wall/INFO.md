# step-wall

The wall file of a time-accurate run with `[IGLOO-Erosion]`: each impact on a wall cell met at a step's events adds
the parcel's mass `M` and its eroded mass `M E` to the open window of that cell and material; each output writes
`OUTPUT/wall<tag>.tec`, the steady wall file's columns over the window's duration (the sum of the steps since the last
output) and the face area: `g-<mat>` = Σ M / (A Δt), `g-ero` = Σ M E / (A Δt), `rdot` = `g-ero` / wall density.

Deck: `erosion/wall-flux`'s `INPUT`, `NoDrag`, `NoHeat`, `erosion/wall-laws`'s `[IGLOO-Erosion]` (A: Oka, B:
Neilson-Gilchrist, wall density 1800), binary particle files; `pop.txt`: `../step-snapshot`'s 15 parcels and three
more of A, group 1, that reach the wall cell (1, 1) in one step after an earlier impact there in the same window
(their masses make every order of their three deposits other than slot order a sum of other bits). 1 stage,
`dt = 1e-4`, outputs after steps 5, 10, 15 (`wall-1`, `-2`, `-3`) and 20 (`wall`). Impacts (step, cell `(j, k)`,
material): window 1: 2 (1,1) A, 3 (2,1) A, 4 (3,4) B; window 2: 6 (5,4) B, 7 and 8 (5,5) A (groups 1 and 2); window
3: 11 (1,1) A, 12 (1,1) A three times, 12 (3,3) A, 14 (3,3) B; window 4: 16 (5,1) B, 17 (3,2) A, 19 (5,5) A. B's
impacts cover both branches of Neilson-Gilchrist (15° and 12° below α0 = 18° and below `k`; 50° and 80° above both).

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| W1 | per window and wall cell, the four columns | `ta_outputs.expected_wall`: the straight lines of `pop.txt`, the two laws as `erosion/wall-laws` writes them | 1e-12 relative; exactly 0 in the cells no parcel reaches |
| W2 | per window and cell, `g-<mat> A Δt` = Σ `M` of the binary exit records with bc 301 in that cell and window (the window's ends: the outputs' times in the step log) | the run's own exit records | 1e-13 relative |
| W3 | one window of 20 steps: per cell `g Δt` = the sum over W1's four windows | W1 | 1e-13 relative |
| W4 | a write due at the last step and the run's last write: `wall.tec` = `wall-4.tec`, one notice | bytes | |
| W5 | an output before the first step: every cell 0, one notice `wall holds zeros (no window has closed yet)` | | exact |
| W6 | three runs at 5 threads: the same wall files, binary exit files and population files | bytes | |
| W7 | steps of `1e-4` and `8e-5` in turn, the clock from 0.37 s (`set_time`): W1 and W2 on its windows (4.6e-4, 4.4e-4, 4.6e-4, 4.4e-4 s); the population after each output holds the closed window's duration | the same oracle on those steps; the sum of the window's steps | 1e-12, 1e-13; 1e-14 relative |
| W8 | the closed window's raw mass sums kept by the population file after each output, per cell and material, in W1 and in W6's runs | the left fold of the `M` of the binary exit records of that window and cell, step by step, group by group, in file order within a group (the deposit order) | bit for bit |
| W9 | outputs off after step 5 (`set_output(.false.)`), the run's last write after step 10: no `wall-1.tec`, one notice; `wall.tec` = one window of steps 1-10 | W1's `wall-1` and `wall-2`: per cell `g Δt` summed | 1e-13 relative |

RED: the set-up refusing `[IGLOO-Erosion]` in a time-accurate run (every leg); the window not emptied at an output
(W1 from window 2 on); the rate over the run's time instead of the window's (W1 from window 2 on); the duration taken
as the number of steps times one step (W7: 9 % off in every window); the duration from the clock at 0 instead of the
window's first step (W7 window 1); `N` in place of `M` (W1, W2); the file of an output without a step written as
zeros (W4); the notice before the first step saying the last window is repeated (W5); the tag dropped (W1: no `wall-1.tec`); the deposits added inside the parallel loop in the order the threads
reach them (W6 when the threads reorder the three deposits of step 12, not certain; W8 whenever the order is not the
deposit order); the deposits in a fixed wrong order, slots reversed (W8; W6 cannot see an order that does not change
with the threads); the window emptied at an output that `set_output(.false.)` turned off (W9). Not RED: the steady
`npdot*m` in place of `M` (the same number in a time-accurate parcel, `M = N m`).

Not seen here: the impact speed at the crossing against the end-of-step speed (`NoDrag`: they are equal); an impact
in a step whose chord crosses a cell row before the wall (the deck keeps every last step in its `(j, k)` column); an
impact after a reflection on a symmetry plane in the same step (the impact velocity then mixes the step's start
velocity with the mirrored end one: its angle is not the crossing's; no face of this deck reflects); gas order 2; a
103 or 104 wall.

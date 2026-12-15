# step-snapshot

The snapshot files of a time-accurate run: at every output (`writeout` after `set_output(.true., tag)`), per material,
`OUTPUT/snapshot-<material><tag>.dat` (`.bin` with `particle-format = binary`), every parcel in flight: `X Y Z U V W T
d_p N ID time` (`N` the number of particles of the parcel, `time` the simulation time of the output, `run_time`), a
zone per group in slot order.

Deck: `erosion/wall-flux`'s `INPUT` (15 × 5 × 5 cells of 0.01 m, face `x = 0.15` coded 301, the other faces 400;
material A in two groups, B in one), `NoDrag`, `NoHeat`. `pop.txt` (15 parcels): 12 reach the wall at known steps
(2 to 19), one leaves through `y = 0.05` at step 8, two stay in flight; no step end lies on a grid plane. 20 steps of
`1e-4` s with 1 stage, an output after every 5th step (tags `-1`, `-2`, `-3`, then the run's last write untagged),
the population written after each output.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| S1 | the text snapshot = the parcels in flight of the population file of the same output, group by group, slot order; and the straight lines of `pop.txt` (`x0 + Σ dt v`, the fates of `ta_outputs.step`), time the sum of the steps | `step_tools.decode_pop`, `ta_outputs.pop_live`; closed form | half a unit of the last printed digit |
| S2 | the binary snapshot = the population, and its `--to-tec` conversion = S1's text file | exact (U, V, W 1e-15 and T 1e-14: the population holds M v and the energy), bytes | |
| S3 | an output before the first step: the parcels of `pop.txt`, time 0 | closed form | as S1 |
| S4 | at 5 threads the same snapshot bytes | bytes | |
| S5 | S1 with the clock from 0.37 s (`set_time`): time 0.37 s + the sum of the steps in the snapshots and the population files | closed form | as S1; 1e-14 relative |

RED: no snapshot file (every leg); the position from the step's start state (`taU0`: S1 off by `dt v` for every moving
parcel); the free slots written (S1 rows of parcels already ended); `m_p` in place of `N` (S1 vs the population); the
zone lines dropped (S1 parse); the time since the population was loaded in place of the simulation time (S5).

Not seen here: the physics of the step (the other `step-*` cases); S1's tie to the population cannot see a defect
common to the snapshot and the population file, which the closed form can only for this ballistic deck; with `NoDrag`
and `NoHeat` the velocity and temperature never change, so a snapshot of the step's start velocity or temperature
stays green (only the positions and the time tell the end state from the start state).

# ta-rank-wedge

The time-accurate step on a two-block axisymmetric wedge in block mode, at 1 and 2 ranks × 1 thread.

Leg A, the walk across the block connection, sector planes and a wall: `step-wedge-wall`'s deck L2
(`tools/make_wedge_case.py --nx 20 --nr 8 --lx 2.0 --blocks 2`, face 4 retagged 300; the blocks joined by a 101 face at
x = 1), Stokes drag, gas order 1, the parcels of its legs n1 (one stage) and fn2 (two stages), `run p 0.05 1`, map 0,1.
n1 walks past x = 1, 7 sector planes and a mirror; fn2's stage-2 lookup lands in block 2 (a stage hand-over) and its
walk passes x = 1 and 4 planes.

Leg B, a release on a wedge inlet in a block rank 0 does not own, swirl on: `make_wedge_case.py --nx 4 --nr 8 --lx 0.04
--omega 5 --blocks 2`, block 1's face-1 cells 402 (gp 0.5 kg/s/m², 1 m/s along x, radius 5.945e-5 m), Stokes drag
(density 1800), NoHeat, gas order 1, `parcels-per-cell = 3`, `run 3 1e-4 500`, maps one rank and 1,0. The axial slip
is 0, so `inj_tools.release_train` is the train: 152 releases (19 per site from step 26 every 25), 32 exits; the site
rates gp A_j, A_j = (r_(j+1)² − r_j²) sin(δ/2) cos(δ/2).

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| W1 | each rank count's end state of n1 and fn2 | `step-wedge-wall`'s closed form | 1e-12 m, 1e-12 m/s, block 2 |
| W2 | `rank_compare.py --pop`, 2 ranks against one | the 1-rank run | exact |
| W3 | the hand-over count: n1 events ≥ 1, fn2 stages ≥ 1; no hand-over line carries the steady sweeps' most of one parcel | | |
| J1 | each layout's release record (count, clock, ID, M), exit IDs, `INJ` lines | the train | 1e-12 |
| J2 | `injection-A.bin`; `outloc-A.bin`, `popout-end.bin`; the `INJ` lines | the 1-rank run | bytes; exact; text |
| J3 | each step's books; the `ANG` line's parcel column; its gas column (`tools/deposit_check.py --ang`) | the 1-rank run | the summation bounds |
| J4 | the hand-over count a + b ≥ 96, the train's parcels that pass x = 0.02 m by step 500; no line with the steady count | the train | |

RED (each alone): the release evaluated on every rank: leg B's train, or the offer's stop on rank 0's zero gas;
`keepOwned` removed from set-up: leg A (the text population stays whole on both ranks); the stage hand-over skipped:
rank 0 rates fn2's stage 2 on block 2's zero gas (leg A's end state, or the non-finite-rate stop); the steady sweeps'
most of one parcel printed on every hand-over line: W3 (n1 `... (stages 0, events 1, sweeps 0), the most of one parcel
0`, fn2 the same with one stage) and J4 (288 hand-overs, the count 0).

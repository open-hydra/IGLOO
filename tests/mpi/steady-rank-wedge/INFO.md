# steady-rank-wedge

Steady block mode on an axisymmetric wedge whose two blocks meet at a 101 face (x = 0.8 m), gas order 2, the parcels
folding sectors after the face.

Deck: `infrastructure/swirl-wedge-2blk-ord2-dual`'s INPUT/ and input.ini with `out-file = S` (three database parcels
from x = 0.105 m, a solid-body swirl); `blocksweep --gas INPUT/solfile.tec --deposits --sweeps 2` at 1 rank and at 2
(map 0,1). K = 1.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`): from sweep K + 1 on every particle file and the source field the 1-rank sweep's; sweeps up to K by the hand-over rule; the hand-over line | the 1-rank sweep | as there |
| B | the legs in text and with `particle-format = binary` | the 1-rank file | byte for byte, sweep 2 |
| F | every leg's sweep-2 trajectories: a parcel with a row beyond x = 0.8 m and, after it, a row pair whose azimuth changes by more than half the wedge's angle | — | present |
| E | the Eulerian moments on from the first sweep (`out-file = E+S`): the legs by the conv rules, sweep 2's `euler1-sweep1.tec` per cell and every variable, through the vertex-class merge at the 101 face and the octant average of gas order 2 | the 1-rank sweep | `steady_rank.compare_eul` (as `steady-rank-101`'s E) |

Measured: K = 1 (3 paths), 6 hand-overs; F: 3 of 3 parcels fold a sector after the face at 1 and 2 ranks; B: 4 binary
particle files, 0 differ. E: 8000 cells × 6 variables, 0 printed differently (N = 632 deposits); a nonzero density in
352 of rank 0's 4000 cells and 428 of rank 1's, 7220 cells without one; the most of one parcel 1.

RED: the receiver not resuming the tail: sweep 2's trajectories differ; the continued parcel's velocity one unit in the
last place off at the restore: B, 3 of 4 binary particle files differ, the source cells too. The gas sample not
restored and the scatter accumulator one unit off both pass: nothing on this deck reads either after the face. E,
the largest |diff|/bound per variable: no Eulerian deposit from a continued parcel: 287 deposits against 632, 2576
cells × variables beyond the bound, ρ 3.53e12, u 1.77e12, v 1.77e12, w 1.77e12, T 1.77e12, n 3.53e12; the arrivals'
moments not summed over ranks: the counts equal, 2576 beyond, the same six ratios.

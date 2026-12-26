# steady-rank-wedge

Steady block mode on an axisymmetric wedge whose two blocks meet at a 101 face (x = 0.8 m), gas order 2, the parcels
folding sectors after the face.

Deck: `infrastructure/swirl-wedge-2blk-ord2-dual`'s INPUT/ and input.ini with `out-file = S` (three database parcels
from x = 0.105 m, a solid-body swirl); `blocksweep --gas INPUT/solfile.tec --deposits --sweeps 2` at 1 rank and at 2
(map 0,1). K = 1.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`): from sweep K + 1 on every particle file and the source field the 1-rank sweep's; sweeps up to K by the hand-over rule; the hand-over line | the 1-rank sweep | as there |
| F | every leg's sweep-2 trajectories: a parcel with a row beyond x = 0.8 m and, after it, a row pair whose azimuth changes by more than half the wedge's angle | — | present |

Measured: K = 1 (3 paths), 6 hand-overs; F: 3 of 3 parcels fold a sector after the face at 1 and 2 ranks.

RED: the receiver not resuming the tail: sweep 2's trajectories differ.

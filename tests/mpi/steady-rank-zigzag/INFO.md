# steady-rank-zigzag

Steady block mode on a channel whose block owners alternate: every parcel goes from rank 0 to rank 1 and back.

Deck: `steady-rank-101`'s on `tools/make_box_case.py --blocks 3` (rank faces at x = 0.05 and 0.1 m, map 0,1,0): K = 2;
the 4-block twin (map 0,1,2,3): K = 3. `-ord2`: gas order 2 with the default mollifier (8 passes); the source field is
then compared by `blocksweep --source-ranks`, every rank's sources against rank 0's after each solve, bit for bit.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`): from sweep K + 1 on every particle file and the source field the 1-rank sweep's; sweeps up to K by the hand-over rule; the hand-over line | the 1-rank sweep | as there |
| S | (`-ord2`) one ` [blocksweep] sweep <s> sources on every rank: <n> values, <d> differ` line per sweep | rank 0's sources | n > 0, d = 0 |

Measured: K = 2 at 2 ranks (25 paths, 2 hand-overs each), K = 3 at 4 ranks; 225 and 300 hand-overs; `-ord2`: 5
source lines on every leg, 7500 values, 0 differing.

RED: the source field mollified on rank 0 only: `-ord2`'s S lines differ.

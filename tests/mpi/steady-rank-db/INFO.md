# steady-rank-db

Steady block mode with database streams whose points lie in both blocks: a stream is pinned on rank 0 and a point in
another rank's block is handed at time 0.

Deck: `tools/make_box_case.py --blocks 2 --no-inlet --gradient 1000` (a 10 m/s gas at 600 K at x = 0, 1000 K/m
along x; the twin `--blocks 4`), `infrastructure/db-injection`'s input.ini (Stokes drag, a row per cell crossed) with
the dimensionless row columns (`traj-variables = mech thermo adim`) and four points: x = 13.7 and 36.3 mm
(block 1), 86.3 and 103.7 mm (block 2), the last two with `temp0 = 0` and `up = 1e30` (the gas temperature and
velocity at the point); a plane at x = 0.1 m, `time-end = 0.012` s, `mollify = off`. K = 1;
K = 3 on the twin. `-ord2`: gas order 2.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`): from sweep K + 1 on every particle file and the source field the 1-rank sweep's; sweeps up to K by the hand-over rule; the hand-over line | the 1-rank sweep | as there |
| T | every leg's last injection file holds each database parcel's row once | IDs 1-4 | exact |
| Q | the scatter quantum line of every sweep (`tools/steady_rank.py`) | the 1-rank line | as text |
| S | (gas order 1) the 2-block deck at 2 ranks on `--gas-ramp 2 -0.2` (U × 0.6 and × 0.8 in sweeps 1 and 2; the two gas-velocity streams set the mean injection speed: the scatter quantum falls from sweep to sweep), `fsample-traj = 5000`, 3 sweeps: each parcel's scatter rows before x = 0.075 m, sweeps 1-3 | the 1-rank run on the same ramp | row for row; the quantum differs between sweeps 1-3 |
| B | `-ord2`: the legs again with `particle-format = binary` (every column real64); from sweep K + 1 on every binary particle file | the 1-rank file | byte for byte |
| T0 | (gas order 1) the twin with the block-3 points only (x = 86.3 and 103.7 mm), at 1 and 4 ranks: each is handed at time 0, then at the face x = 112.5 mm; the legs by the conv rules, the hand-over line's most of one parcel | K = 2 by the rule (the time-0 hand-over counted) | exact |

The scatter quantum sums each stream's rate and averages its injection speed over the streams, each term taken on
the rank that holds the stream's gas; on another rank the two gas-velocity streams' speed is 0, so a term taken on
every rank doubles the rate sum but not the mean speed, and moves the line.

At gas order 2 the receiver's row of the cell a parcel enters takes its dimensionless columns from the sample of the
sender's last right-hand side, which the hand-over carries; the receiver's own sample at the crossing differs from it
in the last place, below the 7 digits of the text files: B compares the binary files.

Measured: K = 1 at 2 ranks (4 paths), K = 3 at 4 ranks (hand-overs 2 and 3 per parcel); 16 and 32 hand-overs; T:
IDs 1-4 on every leg; the scatter quantum 1.161E+04 on every leg. B (`-ord2`): 6 binary particle files per sweep,
0 differ (2 ranks sweeps 2-4, 4 ranks sweep 4). The most of one parcel: 1 at 2 ranks, 3 at 4; T0: K = 2 (2 paths, 2
hand-overs each), 14 hand-overs, the most of one parcel 2.

RED: the time-0 hand-over removed: K sweep 1, exit rows of 2 parcels where the rule gives 0; the scatter terms taken
on every rank: Q, the quantum 2.129E+04 at 2 ranks (3.650E+04 at 4) against 1.161E+04; the hand-over's gas sample
not restored (the receiver's own sample at the crossing): B, the binary trajectory file differs at 2 ranks (sweeps
2-4) and 4 ranks (sweep 4), every text file the 1-rank one; the continued parcel's scatter accumulator not rescaled
to its sweep's quantum (also the library before the rescaling): S, sweep 2 the rows before the face of 1 parcel differ
(1 row more at 2 ranks), sweep 3 of 2 parcels (2 rows); the time-0 hand-over left out of a parcel's count: T0, the most
of one parcel 1 against K = 2 (the main legs pass: their most is reached by the block-1 points, which cross faces
only).

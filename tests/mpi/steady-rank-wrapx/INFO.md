# steady-rank-wrapx

Steady block mode with the periodic x faces (201) as a rank face: the wrap at x = Lx hands the parcel to the rank of
block 1, which opens the image the wrap begins.

Deck: `tools/make_box_case.py --blocks 2 --no-inlet --periodic-x` (map 0,1: the joint at x = 0.075 m and the wrap at
x = 0.15 m are both rank faces; the twin `--blocks 4`, map 0,1,2,3), `infrastructure/db-injection`'s input.ini (five
database parcels from x = 10 mm at 1 m/s in the 10 m/s gas, a row per cell crossed) with `mollify = off` and
`time-end = 0.0172` s: each parcel travels 160 mm, through the joint and the wrap: K = 2; K = 4 on the twin; 6
sweeps. A wrap's face row is the sender's, the re-entry cell's row the receiver's. `-ord2`: gas order 2 with
`--gradient 1000 --wave-y 50` (600 K at x = 0, 750 K at the wrap, 50 cos(2 pi y/Ly) K across y: each parcel samples
its own gas) and the dimensionless row columns (`traj-variables = mech thermo adim`): the re-entry cell's row reads
the gas sample of the parcel's last right-hand side, which the hand-over carries.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`): from sweep K + 1 on every particle file and the source field the 1-rank sweep's; sweeps up to K by the hand-over rule; the hand-over line | the 1-rank sweep | as there |
| I | the 2-rank text trajectories of the last sweep: a zone `segment s image k`, s > 0, k > 0, after the same parcel's `segment s - 1 image k - 1` | — | present |

Measured: K = 2 at 2 ranks (5 paths), K = 4 at 4 ranks; 55 and 90 hand-overs; I: 5 zones.

RED: the receiver not reopening the image the continuation carries: sweeps 3 to 5's trajectories differ from the
1-rank files.

# steady-rank-wrap

Steady block mode with periodic y faces (201) inside each block and a rank face along x: parcels drift up and wrap
through y = Ly before and after the rank face, so a trajectory image is continued across a hand-over and opened on
the receiver.

Deck: `tools/make_box_case.py --blocks 2 --periodic-y` (the twin `--blocks 4`), `standard/drag-stokes`'s input.ini
with `[IGLOO-Physics] body-accel = 0.0 2000.0 0.0`, a plane at x = 0.1 m, `time-end = 0.014` s, `mollify = off`. K = 1;
K = 3 on the twin.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`): from sweep K + 1 on every particle file and the source field the 1-rank sweep's; sweeps up to K by the hand-over rule; the hand-over line | the 1-rank sweep | as there |
| B | the same legs with binary particle files: from sweep K + 1 on every file | the 1-rank file | byte for byte |
| I | the 2-rank text trajectories: a zone that continues its parcel's image across the hand-over, and one that opens an image on the receiver | — | present |
| D | rows by distance (`print-ds = 0.002` in place of `print-dcell`; a wrap writes its two rows, the image count and the last row's reference carried): the 2-block legs in text and with binary particle files, sweeps 2-4; I on the 2-rank text legs; the hand-over rule not applied (it needs a row per cell crossing) | the 1-rank sweep | as conv; binary byte for byte; I present |

Measured: K = 1 at 2 ranks (25 paths), K = 3 at 4 ranks; 100 and 225 hand-overs; B: 6 of 6 binary files equal at
every compared sweep; I: 10 zones continue an image, 5 open one on the receiver; D: 6 particle files per sweep in
text and 6 in binary, 0 differ (sweeps 2-4), and I on its text legs the same 10 and 5.

RED: the receiver not reopening the image the continuation carries: sweeps 2-4's trajectories differ; the wrap count
not restored: every leg, D included (trajectories in text and binary, sweeps 2-4; I and D's I: 0 continued images);
the last row's position not restored: D alone (trajectories in text and binary, sweeps 2-4), every other leg passes.

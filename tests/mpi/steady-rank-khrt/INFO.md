# steady-rank-khrt

Steady block mode with KH-RT breakup: children shed on both sides of the rank face, their IDs from their parent's ID
and their ordinal, whichever rank shed them.

Deck: `tools/make_box_case.py --blocks 2 --stretch 14 --ug 200 --tg 300 --kv 0.5 --rp 1.8e-4` (block 1's 30 cells
along x over 10 mm, block 2's over 140 mm: the rank face at x = 10 mm, inside the reach where the drops shed),
`breakup/khrt-e2e`'s input.ini, phase and property files, a plane at x = 0.1 m, `time-end = 1.2e-3` s, `mollify =
off`; 5 sweeps. The 4-block twin is the unstretched box (rank faces at 37.5, 75, 112.5 mm). `-ord2`: gas order 2.
A child's hand-overs count from where its parent's path reaches its first row.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`): from sweep K + 1 on every particle file and the source field the 1-rank sweep's; sweeps up to K by the hand-over rule; the hand-over line | the 1-rank sweep | as there |
| D | every leg's last sweep: each child's ID child_id(25, parent's ID, ordinal) (`tools/child_ids.py`) | the rule | exact; children born before and beyond x = 10 mm on the 2-block 1-rank leg |
| C | (gas order 1) the shed cap set to C (`IGLOO_TEST_MAX_SHED`), C the fewest children a parent has before the face among the parents with children on both sides: 2 ranks against 1 by the sweep rules, no parent above C children; the parent's log line 'hit the per-call shed cap (C)', its path beyond the face | the 1-rank run | as conv |

Measured (gas order 1): 250 children on every leg, 150 born before x = 10 mm and 100 beyond, 0 off the rule; K = 1
at 2 ranks (275 paths), K = 3 at 4 ranks; 875 and 3300 hand-overs; C: parent 1, C = 6, 150 children with the cap
(250 without), the cap line present, the parent's path to x = 0.15 m.

RED: the shed cap not carried across the hand-over: sweep 2's particle files differ; the child ordinals counted from 1
on each rank: the 2-rank leg stops in the merge, `one parcel's block in two shards` (two children of one ID).

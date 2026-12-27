# steady-rank-khrt

Steady block mode with KH-RT breakup: children shed on both sides of the rank face, their IDs from their parent's ID
and their ordinal, whichever rank shed them.

Deck: `tools/make_box_case.py --blocks 2 --stretch 14 --ug 200 --tg 300 --kv 0.5 --rp 1.8e-4` (block 1's 30 cells
along x over 10 mm, block 2's over 140 mm: the rank face at x = 10 mm, inside the reach where the drops shed),
`breakup/khrt-e2e`'s input.ini, phase and property files, a plane at x = 0.1 m, `time-end = 1.2e-3` s, `mollify =
off`; 5 sweeps. The 4-block twin is the unstretched box (rank faces at 37.5, 75, 112.5 mm). `-ord2`: gas order 2,
its 2-block legs on 3 sweeps. A child's hand-overs count from where its parent's path reaches its first row.

The check runs in parts, each its own ctest entry with its own 1-rank legs (`check.py ... --part <part>`):
`mpi-steady-rank-khrt-b2` (the 2-block legs and D), `-b4` (the 4-block twin and D), `-cap` (C), `-ramp` (R),
`-euler` (E), `-cut` (X), `-shed` (S); `mpi-steady-rank-khrt-ord2-b2`, `-b4`, `-bin` (B). A 1-rank leg runs 2 sweeps on its fixed
gas: its sweep 2 must be its sweep 1 byte for byte (every particle and field file, the deposits dump but its SWEEP
line, root's scatter quantum lines), and stands for the later sweeps.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`): from sweep K + 1 on every particle file and the source field the 1-rank sweep's; sweeps up to K by the hand-over rule; the hand-over line | the 1-rank sweep | as there |
| D | every leg's last sweep: each child's ID child_id(25, parent's ID, ordinal) (`tools/child_ids.py`) | the rule | exact; children born before and beyond x = 10 mm on the 2-block 1-rank leg |
| R | (gas order 1) a gas that changes, then holds: 2 ranks on `--gas-ramp 2 -0.05` (U × 0.90 and × 0.95 in sweeps 1 and 2, the file's after), 5 sweeps, again at 2 threads per rank | the 1-rank sweeps on the file's gas; root's shared-key line | sweeps 4-5 by the conv rules; the count above 0 in a sweep up to M + K = 3, 0 after; items of one key in rank order, by their first row's block; 2 threads: the same bytes and counts |
| B | `-ord2`: the 2-block legs with `particle-format = binary`, 3 sweeps | the 1-rank file | byte for byte, sweeps 2-3 |
| C | (gas order 1) the shed cap set to C (`IGLOO_TEST_MAX_SHED`), C the fewest children a parent has before the face among the parents with children on both sides: 2 ranks against 1 by the sweep rules, no parent above C children; the parent's log line 'hit the per-call shed cap (C)', its path beyond the face | the 1-rank run | as conv |
| E | (gas order 1) the Eulerian moments: the 2-block legs with `out-file = E+S`, 3 sweeps, by the conv rules; the euler field `euler1<tag>.tec` per cell and every variable from sweep K + 1 on (the drops lose mass and shed children on both sides of the face) | the 1-rank sweep | `steady_rank.compare_eul` (as `steady-rank-101`'s E) |
| X | (gas order 1) hand-overs inherited at birth: 3 blocks cut at x = 1 mm (before the reach where the drops shed) and 123 mm (`make_box_case.py --xfaces`), `time-end = 8e-4` s (the parents end before the second face, the children ahead of them past it), map 0,1,2 against 1 rank, 4 sweeps, by the conv rules; K by the rule reached only by children born after their parent's first hand-over (a path's own hand-overs fewer); the hand-over line's most of one parcel | K = 2 | exact |
| S | (gas order 1) a parent shedding on three pieces, rank 0, rank 1, rank 0 again: a 1-rank probe on 3 blocks cut at x = 1 mm and XS = 10 mm picks the parent P with 4 children or more born before XS and one beyond whose 3rd and 4th births lie farthest apart, XA their mid-point; the deck cut at XA and XS, map 0,1,0, 4 sweeps, 2 ranks against 1 by the conv rules; every child's ID by D's rule | K = 2; the rule | exact; no particle-file items sharing a key from sweep K + 1 on; P's children on the 1-rank leg: 3 before XA, at least 1 between XA and XS, at least 1 beyond XS |

Measured (gas order 1): 250 children on every leg, 150 born before x = 10 mm and 100 beyond, 0 off the rule; K = 1
at 2 ranks (275 paths), K = 3 at 4 ranks; 875 and 3300 hand-overs; C: parent 1, C = 6, 150 children with the cap
(250 without), the cap line present, the parent's path to x = 0.15 m. R: items sharing a key 0, 90, 39, 0, 0 per
sweep, the same at 2 threads; sweeps 4-5 0 of 6 particle files differ, 0 source cells printed differently; 75
pairs of trajectory items of one key, every one from two ranks and in rank order; 0 files differ between 1 and 2
threads. B (`-ord2`): 6 binary particle files per sweep, 0 differ; `-ord2`'s 2-block legs 525 hand-overs (3 sweeps).
The most of one parcel: 1 at 2 ranks, 3 at 4. Every 1-rank leg: sweep 2 equals sweep 1 in 9 of 9 files (10 of 10 on
E's legs). E: sweeps 2 and 3, 1500 cells × 6 variables, 0 printed differently (N = 13075 Eulerian deposits), a nonzero density in
all 750 cells of each rank. X: 275 paths, K = 2, reached by 250 children, each born after its parent's first
hand-over, a path's own hand-overs at most 1; the parents' last x at most 0.1210 m, the children's at most 0.1387 m;
850 hand-overs, the most of one parcel 2.

RED: the steady merge without the shared-key count (the time-accurate merge's stop): R stops, `rank-file merge: one
parcel's block in two shards, OUTPUT/trajectories-A-sweep1`; equal keys in reverse order: R, `parcel (1, 29, 0) of rank
1's block before rank 0's` (children born twice); the count not incremented: R, `shared keys [0, 0, 0, 0, 0]`; the
scatter accumulator restored one unit in the last place off: B, the binary scatter file differs in sweeps 2-3, every
text file passes. The shed cap not carried across the hand-over: C, sweep 2's particle files differ; the child
ordinals counted from 1 on each rank: `-b2`, the 2-rank leg's files differ from sweep 2, 200 items share a key in each
of sweeps 2-5 (2-3 on `-ord2-b2`; children of one ID born on both ranks), D finds a zone out of parcel order; the
twins pass (every child born in block 1). The pinned parcels' diameter left at its end-of-sweep value by
`reset_state` from the second sweep on: every part, each 1-rank leg's sweep 2 differs from its sweep 1 (1 of 9 files
equal, 1 of 10 on E's leg, 0 of 9 on X's). A child's hand-over count started from
zero instead of its parent's: X, the most of one parcel 1 against K = 2 (the 4-block twin passes: its parents cross
all three faces themselves). E, the largest |diff|/bound per variable: no Eulerian deposit from a continued parcel:
7275 deposits against 13075, 2250 cells × variables beyond, ρ 1.65e11, u 1.62e10, n 1.66e11, T 0.018 (within its
bound: the drops enter at the gas's 300 K, the 401 inlet's temperature factor 1, so a cell's temperature hardly
moves whichever deposits are lost); the
arrivals' moments not summed over ranks: 3000 beyond, ρ 1.72e11, u 8.61e10, T 8.61e10, n 1.72e11. v and w are 0 in
every cell of this channel on both legs; the wedge's E catches them.

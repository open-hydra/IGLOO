# cut-box-shift — the entry into an owner block inside a cut cell

**The mesh.** `refusals/cut-shift`'s `INPUT/` (linked): drag-stokes's box (60 x 5 x 5 cells, dx = 2.5 mm) is G,
block 1, cut by H = x in [20.3 dx, 30.3 dx] (block 2, 10 x 5 x 5 cells, faces 1 and 2 on the cut, 105): G's cell 21 is
open 0.3 and merged with cell 20 (25 groups, held by cell 20), cells 22-30 retired, cell 31 open 0.7.

**The run.** drag-stokes's physics at gas order 1, mollify off, `out-file = ALL`. A parcel's step that starts in G's
cut cell 21 ends where it enters H, at x = 20.3 dx (the in-flight test, refined to the piece's plane), and the owner
rule gives the parcel to H's cell 1; it leaves H through H's face 2 into G's cut cell 31.

**The oracle.** Every parcel stays in its (j, k) row, so the share of the composite x-momentum an owner cell holds is
a closed form: [v(x_out) - v(x_in)] / (25 [v(0.15) - v(x0)]) over the cell's open x-range (the group of cells 20 and
21: [19, 20.3] dx; H's cell i: [19.3 + i, 20.3 + i] dx; G's cell 31: [30.3, 31] dx), v(x) Stokes relaxation from
v(x0) = 0.1 u_g at the injection point x0 = 1e-8 m.

| id | kind | assertion |
|---|---|---|
| E1 | target | the setup line: 1 pair, 50 facelets 105, 0 106, 50 cut cells (25 groups), 225 retired cells |
| K1 | target | the crossings line: 25 entries, 25 exits, 0 retired or handed, 0 lost |
| S1 | target | every owner cell's share against the closed form to 8.7e-7 (100 x the floor below); H's share printed |
| S2 | target | G's retired cells 0 in every field; the group's other member (cell 21) 0 in `source.tec` and its holder's values in `euler1.tec` |
| S3 | target | the deposited composite: raw = final (no smoothing) |
| R1 | target | `print-dcell = 1`: each parcel's rows are its injection row, one row at every crossing and its exit row, nothing else, to half the F12.6 quantum: G's faces x = k dx (k = 1-20), the owner entry x = 20.3 dx (the step from the cut cell into H is a crossing), H's faces x = (20.3 + i) dx (i = 1-10), G's faces x = 31-59 dx, the outlet: 62 rows |
| C1, C2 | control | 25 exits at x = 0.15; no stuck, no-progress or maxIter line |

**Floor.** The same oracle on the box as one block (`make_cut_case.twin`, this `input.ini`) run by a binary
without the tracking on a cut-overlap mesh (ifx 2023.1.0, one thread): 8.667e-9 (`check.py --floor <run dir>`; a segment ends up to 1e-8 m past
the face it crosses). The cut run measures 8.667e-9 too, H's share 0.006810387 as the closed form.

**RED.** The in-flight test off (the parcel enters H only at G's retired cell 22): S1 4.06e-5, H's share 0.005794446
(14.9 % short), H's cell 1 at 0.2796 of its value, the group's share +44 %. The owner rule off: the parcels stop at
the piece's plane in cell 21 (25 stuck lines), K1 (0, 0, 0, 0), H's share 0. The owner entry counted as a crossing
without its row (the row flag left to the face exits): R1 61 rows on each of the 25 parcels, x = 20.3 dx missing; every
other gate passes.

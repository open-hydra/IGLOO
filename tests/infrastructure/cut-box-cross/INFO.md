# cut-box-cross — drag-stokes's box cut by an owner block

**The mesh.** drag-stokes's box (60 x 5 x 5 cells, dx = 2.5 mm; the inlet 401 on face 1, every other face 400) is G,
block 1; H, block 2, is x in [20 dx, 30 dx] on G's grid lines (10 x 5 x 5 cells, its nodes G's bit for bit): its faces
1 and 2 lie on the cut (105), its four lateral faces on G's walls (400). G's cells 21-30 are retired, cells 20 and 31
cut and wholly open, the faces 20|21 and 30|31 closed (BCB's rule for a piece on a node plane of G). `INPUT/` is
written by `refusals/make_cut.py` (`tools/make_cut_case.py cross`); `phase.txt` and `properties.dat` are links to
`tests/common/`, as drag-stokes's.

**The run.** drag-stokes's physics at gas order 1, mollify off, `out-file = ALL`: 25 parcels (one per (j, k) row) cross
G, H and G again on straight +x paths. A parcel's step out of G's cell 20 lands in G's retired cell 21, and the owner
rule gives it to H's cell holding the point; it leaves H through H's face 2 (105) into G's cell 31 through the
facelet's donor.

**The twin.** The box as one block written the same way (`make_cut_case.twin`: G's nodes, bc and inlet), run by
`check.py` with this `input.ini` into `ref-1blk/`: the owner rule changes the block a parcel is tracked in, not its
trajectory, so the twin is the oracle cell for cell (G's cell i is box cell i, H's cell i box cell 20 + i).

| id | kind | assertion |
|---|---|---|
| E1 | target | the setup line `1 pair(s), 50 owner facelets (105), 0 cut-block facelets (106), 50 cut cells (0 groups), 250 retired cells` |
| K1 | target | the crossings line: 25 entries into the owner block, 25 exits from it, 0 retired or handed, 0 lost: each parcel changes block by ownership once each way |
| K2 | target | the block-change line: 25 via the connected cell (the exits through H's 105 face), 25 via the block sweep (the entries), 0 rim exits |
| X1 | target | the twin's trajectory rows away from x = 20 dx and 30 dx, and its exit records, equal as sorted multisets |
| F1 | target | `source.tec` and `euler1.tec` per owner cell against the twin's box cell to 1e-12 of each field's scale; G's retired cells exactly 0 in every field; the `cut_class` column 1 on G's cells 20 and 31, 2 on 21-30, 0 elsewhere and on H |
| F2 | target | the deposited composite of the log, raw equal to final (no smoothing), against the twin's source summed over the box, to 1e-12 of its Σ\|S\| per component |
| C1 | control | 25 exits, every one at x = 0.15 |
| C2 | control | no stuck, no-progress or maxIter line |

**Floor.** The twin written by the box writer (`make_box_case.py`) differs from G's nodes in the last bits, and a
segment ends up to 1e-8 m past the face it crosses: against it, 8 trajectory rows and 1.9e-8 of the field scale move.
Written by the same writer the trajectory files are the same bytes and the fields agree to 2.9e-16 of the scale
(F1), 8.0e-16 (F2), ifx 2023.1.0, one thread.

**RED.** On the reader that refused every cut mesh: the setup stops (`IGLOO: boundary code 105/106 (cut-overlap) is
not supported by this version`). With the owner rule off (the search of H skipped): K1 (0, 0, 250, 0), K2 0 and 0,
the parcels held by G's retired cells (cell 21 Fx -8.3e-6 per row), H's cells 0 (3.3e-3 of the scale from the twin in
H's cell 1).

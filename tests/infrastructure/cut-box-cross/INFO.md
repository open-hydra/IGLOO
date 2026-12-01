# cut-box-cross — drag-stokes's box cut by an owner block

**The mesh.** drag-stokes's box (60 x 5 x 5 cells, dx = 2.5 mm; the inlet 401 on face 1, every other face 400) is G,
block 1; H, block 2, is x in [20 dx, 30 dx] on G's grid lines (10 x 5 x 5 cells): its faces 1 and 2 lie on the cut
(105), its four lateral faces on G's walls (400). G's cells 21-30 are retired, cells 20 and 31 cut and wholly open,
the faces 20|21 and 30|31 closed (BCB's rule for a piece on a node plane of G). `INPUT/` is written by
`refusals/make_cut.py` (`tools/make_cut_case.py cross`); `phase.txt` and `properties.dat` are links to
`tests/common/`, as drag-stokes's.

**The gate.** `refuse-cut-box-cross`: the reader accepts the mesh, with the setup line

```
 [IGLOO] cut-overlap: 1 pair(s), 50 owner facelets (105), 0 cut-block facelets (106), 50 cut cells (0 groups), 250 retired cells
```

and the setup then stops with `IGLOO: boundary code 105/106 (cut-overlap) is not supported by this
version`, as every valid cut-overlap mesh does while no parcel is tracked on one. Not RED on a reader without the cut
(it stops at the first 105 record with the same text); RED on a reader that refuses a valid cut mesh.

# dual-face-tie

Database streams that start on a face, an edge or a node of the gas dual mesh (gas order 2) take the dual cell of the
face rule: among the cells holding the point, those the velocity points into (a component across a face above the
containment tolerance over the cell's diagonal, of the speed), then, where it has no component across a face, those
the gas velocity at the point points into, then the one whose centre (the mean of its nodes) is closer, then the
lowest index (layer, row, column). At the injection and at every crossing after it. The deposit lands on one side of
the face only, and no crossing is written at the injection. The gas of these decks runs along x but on deck P2V, so
along a face the lowest index decides on the uniform decks, the closer centre on the graded deck (rows 0.8 times as
thick as the one below) and the gas on P2V.

| leg | deck | start | velocity | expected |
|---|---|---|---|---|
| P2D-Y+ | planar 60 x 5 x 1 | dual face y = 0.025 m | (5, 0.5, 0) | row 2 gets no deposit |
| P2D-Y- | planar | dual face y = 0.025 m | (5, -0.5, 0) | row 4 gets none |
| P2D-Y0 | planar | dual face y = 0.025 m | (5, 0, 0) | equal distances, the lowest index: row 4 none, rows 2 and 3 equal |
| P2D-N | planar | dual node (centre of cell (5, 3)) | (5, 0.5, 0) | column 4 and row 2 none |
| P2G-Y0 | planar, graded | dual face through the centre of row 3 (31.53 mm) | (5, 0, 0) | the upper dual row's centre is closer (4.35 against 5.41 mm): row 2 none |
| P2G-Y- | planar, graded | the same face | (5, -0.5, 0) | the velocity before the distance: row 4 none |
| P2G-N | planar, graded | dual node (centre of cell (5, 3)) | (5, 0, 0) | the velocity along x, the closer centre along y: column 4 and row 2 none |
| P2V-G+ | planar, the gas (10, 1, 0) m/s | dual face y = 0.025 m | at rest | the gas before the distance and the index: row 2 none |
| P2X-Y0 | planar, the top of row 4 at y = 44 mm up to x = 0.05 m, 36 mm beyond | dual face y = 0.025 m | (5, 0, 0) | the closer centre at the crossings: the lower dual row before (5 against 6 mm), the upper one after (4 against 5 mm): row 4 none in columns 6-18, row 2 none in 24-60 |
| A-E0 | `sym-plane-skate`'s box, 60 x 5 x 5 | dual edge y = z = 0.025 m | (5, 0, 0) | the lowest index: row 4 and layer 4 none; rows 2 = 3, layers 2 = 3 |
| A-E+- | the box | dual edge | (5, 0.5, -0.5) | row 2 and layer 4 none |
| P2R-C9 | planar 60 x 10 x 1, the gas at rest | the wall y = 0, the centre of column 9 | (0, 1.67, 0) | comes to rest on the dual face x = 21.25 mm, held within the band only: R1-R3 |
| P2R-C5 | the same | the centre of column 5 | (0, 1.67, 0) | the same inside its cell: R1-R3 |
| P2R-C9+4ulp, P2R-C5+4ulp | the same | 4 ulp right of the centre of column 9 (5) | (0, 1.67, 0) | the left dual cell, the lowest index, holds the point within the band only: R1-R3 |

Each leg also runs with every on-face coordinate moved by -4 and +4 ulp (`SHIFT` in `check.py`): the rows and the
deposit must not change (F4). The case's own run is A-E0; `check.py` runs the other legs in `OUTPUT/legs/` from copies of `input.ini`.

Checks: F1 the cells named get `Fx = 0` exactly and the other side a deposit; F2 the equalities to 1e-12 of the
field's largest value; F3 no trajectory row within 1e-6 m of the injection but the first; F4 the displaced runs equal
in row count and in `Fx` to 1e-5 of scale: 7 times the largest response to the 4-ulp shift measured with the cells
unchanged (1.4e-6, P2D Y0; the others 4e-8 to 1e-6: the integration restarts from the shifted point), where a wrong
cell moves `Fx` by 0.92 to 1.0 of scale (P2D Y0, P2G Y0 and N at +4 ulp, A E0 on the solver without the rule) or
changes the row count. The P2R legs, without the shifts: R1 the run ends without the record guard's stop; R2 one
exit record, at the start's x and at y0 + v0 tau to 1e-6 m (the record's digits), tau = rho_p d^2 / (18 mu) of the
Stokes drag in the gas at rest (6.0816 mm); R3 its time between t_r = tau ln(v0 / 1e-8 m/s), when the speed reaches
the solver's rest speed (0.069 s), and t_r + 0.3 s, 15 segments of 20 rest steps of 1e-3 s (the stuck ending comes 11
segments after t_r: 0.3036 s).

RED on the solver without the rule: 59 failing lines (the legs before P2X-Y0), F1 26 (the P2D, P2G and A legs: a deposit on the side that
must read 0, e.g. P2G Y0 row 2 Fx 2.785e-05, A E0 layer 4 Fx 1.155e-05), F2 4, F3 11 (a crossing row within
1e-6 m of the injection), F4 18. On the solver without the gas level: P2V-G+ 6 lines, at 0 and +-4 ulp F1 (row 2
gets `Fx` 6.727e-08, the largest 1.046e-04) and F3 (a crossing row at the injection). With the search at a crossing (`advanceGasCell`) not
given the velocity, so that it takes the neighbour across the exit face: 21 lines, A-E0 at 0 and +4 ulp, P2D-Y0 at +4,
P2G-Y0 and P2G-N at -4, P2X-Y0 at -4, 0 and +4 (row 4 gets no deposit past the step). On the solver that took the geometry cell's
estimate for a point the dual cell holds within its band only: 9 lines, 3 for each of P2R-C9, P2R-C9+4ulp and
P2R-C5+4ulp: the run exits 1 on the record guard (R1) and the record's time is 2.345e+07 s (R3); the position stays
the closed form's (the parcel is at rest there). P2R-C9 at the face reaches that state through the last bits of the
centres (with ifx 2024.1); the +4 ulp legs through the rule.

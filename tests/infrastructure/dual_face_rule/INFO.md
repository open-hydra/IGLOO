# INFO — dual_face_rule (the face rule of a gas dual cell)

At gas order 2 a parcel lies in a dual cell of the gas mesh (its nodes are the cell centres). A point within the
containment tolerance of a face, an edge or a node shared by several dual cells is held by each of them;
`dualTieState` and `pickTie` (`src/lib/geometry.f90`) choose one, over every cell that holds the point at once:
(1) the cells the velocity leaves through none of the faces the point lies on (a component along a face's outward
normal above the band's relative size — the containment tolerance over the cell's diagonal — of the speed leaves
through it: a normal built from nodes far from the origin carries rounding up to that size), then, where the
velocity has no component across a face the point lies on, the cells the gas velocity at the point leaves through
none of those faces, by the same test (the parcel at rest or moving along the face goes where the gas pushes it), (2) among them the cell whose centre — the mean of its nodes —
is closer to the point, two distances equal when they differ by no more than the containment tolerance, (3) among
those the lowest index, the layer k first, then the row j, then the column i. On an axisymmetric wedge the distance
is taken to the point's meridian position, where the gas is sampled.

## Tests (`test_dual_face_rule.f90`, ctest `test_dual_face_rule`, labels `unit;infrastructure;geometry`)

Cells 50–150 m from the origin, rotated at random, their nodes computed once as a mesh holds them.

| id | compared | status |
|---|---|---|
| R1 | 3D, two boxes sharing a face, edge h = 1e-2, 1e-4, 1e-6 m, 200 orientations × 1000 points of the face (1 % of h clear of its edges); the upper box as wide as the lower one, then 0.7 as wide: the box the velocity points into (random directions at least 1e-5 off the face), else (one point in ten moves along the face or rests) the narrower box, the lower one when they are equal | GREEN, 0 of 200000 at every edge and width; with the fixed 1e-12 threshold 84 and 209 (h 1e-2), 4859 and 4961 (1e-4), 4961 and 4956 (1e-6) |
| R2 | 2D, two quads sharing an edge, the same | GREEN; with the fixed 1e-12 threshold 332 to 5081 of 200000 |
| R3 | 3D, the eight boxes around a node, the 27 velocity patterns of components −1, 0, +1, the upper boxes as wide as the lower ones, then 0.7 as wide along each axis: along each axis the side of the component, at 0 the narrower side, the lower one when equal | GREEN, 0 of 5400; with the fixed 1e-12 threshold 1749 and 1865 |
| G | 2D, the four quads around a node of a sheared lattice (node (a, b) at ((a + s b) h, b h), s = 0.1, 0.3, 0.6), the point on the node at rest, the four cells handed over in four orders: the lower right one every time (it and the upper left are nearest, the lower row first) | GREEN |
| G witness | the two x-faces at the node decide apart by their nearer centres (the lower one: right, the upper one: left): a rule applied face by face is not this one there | 1800 nodes |
| W | witness (R2's points): the strict 2D edge test puts some point of the shared edge in neither or both quads | 6 points |
| T | witness (R1's equal boxes): the two centre distances differ in floating point for some point — the tolerance, not exact equality, decides | 599995 points |
| V | R1's boxes and R2's quads, h and widths as R1, 200 orientations × 100 points of the face moving along it or at rest, the gas velocity at least 1e-5 off the face in nine points of ten: the cell the gas points into; else (the gas along the face too) R1's answer | GREEN, 0 of 20000 at every edge and width, 3D and 2D |
| I | the gas interpolation on a shared face: random node values (the face's nodes shared), `interp2ndOrder` in two boxes and `interp2ndOrder2D` in two quads at the R1/R2 points, equal to 4 × (the tolerance / h) × the node values' range plus round-off; non-vacuous: the two cells' first nodes differ by more than that on at least half the points | GREEN, 0 apart in 3D and in 2D; first nodes apart on every point |
| N | a point that is not finite: every centre distance NaN, three cells, with and without the gas level: the lowest-index cell | GREEN, (5, 5, 5) both |

## RED

- **Before the rule** (`dualTieState` and `pickTie` absent): the test does not link.
- **A fixed velocity threshold of 1e-12** (in place of the band's relative size): R1, R2 and R3 fail on the points
  that move along the face or rest, decided by the rounding of the normal (counts in the table).
- **Level 2 removed from `pickTie`** (the distance selection skipped): the graded legs of R1 and R2 fail on the
  points that move along the face or rest, and R3's graded leg on its zero-component axes: R1 20098 to 20226 and R2 19958 to 19981 of 200000,
  R3 3800 of 5400.
- **No guard on the distance level** (`sel = sel .and. dist <= dmin + tol` whatever it leaves): N fails, both
  choices the indices `huge(1)` (2147483647), outside the block.
- **Exact equality in place of the tolerance** (`dist <= dmin`): the equal-width legs of R1, R2 and R3 fail where the
  bits put the upper centre nearer: R1 9362 to 9870 and R2 9920 to 10404 of 200000, R3 2312 of 5400.
- **The gas level removed** (`pickTie` without `notOutG`): V fails where the gas points to the side the distance
  and the index do not give: 8921 to 9083 of 20000
  in every leg.
- **A choice made face by face** (the x side from the lower x-face, the y side from the left y-face): G gives the
  upper right cell at every shear, the farthest of the four: about the node the centres lie at ((±1 ± s)/2, ±1/2) h,
  the lower left and upper right ones at the squared distance ((1 + s)² + 1) h²/4, the other two at ((1 − s)² + 1) h²/4,
  so the lower x-face decides right, the upper one left, the left y-face upper.

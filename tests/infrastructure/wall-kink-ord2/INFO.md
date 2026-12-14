# wall-kink-ord2 — a parcel past the outer edge of the gas dual of a 2D block

Gates that a parcel of a single-layer (2D) block which leaves the gas dual mesh through its outer edge, near a wall,
goes on to the wall instead of being given up.

## What it covers

Under `gas-order = 2` a parcel is tracked on the gas dual mesh, whose nodes are the cell centres and, one step past
each boundary face, the ghost nodes `2 x_face − x_cell` ([fill_dual_nodes](../../../src/lib/allocation.f90)). The
wall row of the dual ends at the chord between two ghost nodes. On a straight wall the chord lies half a first cell
beyond the wall; where the wall turns toward the fluid it leaves the wall and crosses the fluid: across the kink of
this V wall it lies `S Δx/2 − h₁/2` = 245 µm above the kink node. The strip of fluid under it is inside the
block's geometry cells and in no dual cell of the block.

A parcel that reaches the chord there is outside its dual cell through an edge with no dual cell beyond. That is no
gas-cell change: the geometry test, on in the wall row, ends the trajectory at the wall, and until then the gas is
the wall-row cell's sample at its nearest point (the 2D interpolation clamps to the cell). Taken as a gas-cell
change instead, the cell search finds no cell, the indices stay, the next step is cut to nothing at the same edge, and
the zero-progress guard gives the parcel up ("no net progress"). Past the edge, the step must also be timed on the
geometry cell: timed on the dual cell, a ray from a point outside it that moves away meets no edge, the estimate falls
to `eps/|v|`, a segment covers 20 eps = 0.2 µm, and after ten segments with no crossing the parcel is given up
("stuck in cell").

## Fixture

`make_fixture.py` (committed, run once) writes `INPUT/solfile.tec` and `INPUT/bc.txt`: 20 × 24 × 1 cells, the wall
`y_w(x) = S |x − 0.05|` with `S = 0.1` and its kink at a node, vertical i-lines `Δx = 5 mm` apart, the j-lines the
wall shifted up by `h₁ (1.3ʲ − 1)/0.3` with `h₁ = 10 µm` (first row 500 times longer than high), `LZ = 5 mm`. Face 3
is the 301 wall, faces 1, 2, 4 are 400, faces 5/6 the slab planes. The gas is uniform and at rest. Six parcels with
`drag = NoDrag` move on straight lines from `y = 8 mm`: parcels 1, 2 straight down, 3, 4 oblique onto the right and
left branch, all four onto the wall inside the strip; parcels 5, 6 onto the straight branches, where the chord lies
beyond the wall (the controls).

## Oracle

A NoDrag parcel moves on its injection line; its exit point is that line met with the V wall, computed in `check.py`.

| check | asserts |
|---|---|
| K0 | the run took the planar single-layer path |
| K1 | no parcel given up (`no net progress`, `stuck in cell`, ...) |
| K2 | six exit rows, one per parcel, each through the 301 wall |
| K3 | each exit point on the parcel's line and on the wall, within 2e-6 m |
| K4 | **non-vacuity**: the ghost chord over the exit point of parcels 1–4 lies at least 40 µm above the wall (215 / 125 / 95 / 45 µm), over that of parcels 5, 6 below it (−5 µm); the chord is built from the solfile's nodes as the solver builds it |

## Verified

**RED** on a tracker that takes every exit from the dual cell of a 2D block as a gas-cell change: parcels 1–4 given
up with `no net progress`, their exit rows `bc 0` at `y = 0.000245`, the chord; parcels 5, 6 exit through the wall
at their oracle points. **RED** on a tracker that keeps the outermost cell past an outer edge but times the step on
the dual cell: parcels 1–4 given up `stuck in cell` 8–41 µm into the strip (`bc 0` at `y` 0.000204–0.000237).
**GREEN** here: six 301 exits at the oracle points.

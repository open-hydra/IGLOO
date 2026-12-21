# Following a Parcel

After each step IGLOO tests whether the parcel is still in its cell. When it is not, it finds the face the parcel
crossed and the cell beyond it.

## Leaving a cell

At the second gas order a parcel is tracked in two meshes at once: the geometry cell, for the deposits and the
boundaries, and the gas dual cell, for the interpolation. A step ends when the parcel leaves either. The geometry test
is needed only in the dual cells on a block boundary; in the interior, leaving the dual cell is the one test. A parcel
whose material absorbs or is removed from ([Coupling with other solvers](../../../development/coupling.md#receiving-mass))
takes the geometry test at every step: what it holds, absorbs and loses is booked in the geometry cell it is in.
Inside an interior dual cell those stops are not crossings: the trajectory rows do not see them.

A step that leaves its cell is refined onto the exit face ([A Segment](../time/segment.md)): the
distance to the face along the motion, from a ray–triangle intersection, sets the shorter step. When the ray grazes a
triangle split and finds no face, the step is simply divided.

## The next cell

The search starts from the face the parcel left through and steps into the neighbour across it, using the structured
connectivity: no scan of the mesh. After a boundary event (a reflection) the search is wider, around the last known
cell. A block, and a cell in it, is tried only when its bounding box holds the point. When no block holds the point,
the search runs once more with every box widened by the containment tolerance, so that a point that rounding left a
few units outside the domain boundary is still found in its cell.

## A parcel on a face of a gas dual cell

A point within the containment tolerance of a face shared by gas dual cells (a parcel injected at a cell centre, or
one moving along such a face, edge or node) belongs to one of the cells that hold it, chosen in four steps:

1. the cells the parcel's velocity points into: those it leaves through none of the faces the point lies on (a
   component along a face's outward normal above $\tau$ of the speed leaves through it, $\tau$ the containment
   tolerance over the cell's diagonal: the relative rounding of a normal built from nodes far from the origin stays
   below it);
2. where the velocity has no component across a face the point lies on (the parcel at rest or moving along the
   face), among them the cells the gas velocity at the point leaves through none of those faces, by the same test;
   the gas velocity is the interpolation the integration samples, taken in the lowest-index cell holding the point
   (continuous across the faces, so the same in each of them; on an axisymmetric wedge rotated to the parcel's
   azimuth, as the parcel's velocity is);
3. among them, the cell whose centre is closer to the point, the centre being the mean of the cell's nodes, where
   the interpolation's local coordinates are one half (on an axisymmetric wedge the distance is taken to the point's
   meridian position, the one the interpolation samples); two distances that differ by no more than the containment
   tolerance are equal;
4. among those, the cell of lowest index, the layer index first, then the row, then the column (the storage order).

The choice is made once over every cell that holds the point, so it does not depend on the cell the search reached
first, except where cells overlap: a degenerate dual cell whose holders lie two indices apart, or a cell that holds the
point farther than 1024 containment tolerances from its faces while another holds it too (the search then keeps the
cell it reached). On a uniform mesh the centres around a face are equally far and the lowest index decides when neither the
velocity nor the gas has a component across the face. The gas is interpolated only when more than one cell holds the
point and the velocity has no component across one of its faces. Every choice of a dual cell takes this rule: at the injection (after the injection
velocity is set; a stream that takes the gas velocity is placed at rest, takes the gas interpolated at its point -- the
same in every dual cell that holds the point -- and is placed again with that velocity), after a crossing, at a child's birth, and in each stage of a time-accurate step (from the stage
state's velocity, mirrored with it past a symmetry plane). A parcel already in a dual cell stays in it while it lies
within the tolerance of its faces, so no crossing is taken where no choice is made. In 2D, when such a parcel moves
along the edge of a dual cell that holds it only within the tolerance, a ray from it meets no edge of that cell: the
step then takes its length from that cell's residence from the point moved inside by the tolerance (past an outermost
dual cell's outer edges, from the residence in the geometry cell).
The geometry cells keep their own tests: the rule concerns the gas dual mesh of the second gas order.

## Crossing a block interface

When a step leaves through a connected face (a conformal or periodic connection, or a chimera face), the search first
tries the cell the connection names: the partner cell, the partner after the periodic shift, or the chimera donors by
decreasing weight. Otherwise it searches the current block, then every other block in turn; the first that holds the
point takes the parcel. The tests include their tolerance, so a conformal interface leaves no gap.

At the second gas order a step always ends at a block face, since the parcel changes block there. Within a single block
it ends there only for a parcel whose dual cell lies on the block boundary, or whose material absorbs or is removed
from. The deposits add over the cut step; the
averaged velocity and temperature move at second order in the step
([Block interfaces](../fields/index.md#block-interfaces)). The gas stencil is then sought in the new block's own dual
mesh.

## The face crossed

The face a parcel left through is the one the ray from its previous position to its new one hits, or else the one the
reversed ray from the new position hits. A ray parallel to a triangle, in its plane or along an edge, does not hit it,
so a parcel on a face, an edge or a corner is not stopped by the faces it lies on. When both rays miss, the face is the
one, among those that reject the point, whose nearer plane is closest; when none rejects it, the face at the smallest
non-negative distance; when no distance is non-negative, the face whose plane is nearest.

## Boundaries

What each boundary code does to a parcel: [Boundary Conditions](../../../user/boundary-conditions.md). Three act during
tracking:

**Axisymmetric wedge.** The containment test also carries the azimuth band, so a step ends when the parcel reaches a
sector plane, as at any face. The parcel's position and velocity are then rotated about the axis by one sector, back
into $[-\Delta\theta/2, +\Delta\theta/2]$, the sector angle taken from the mesh. A sector crossing is not a cell
crossing. A parcel on the meridian plane is not moved.

**Periodic transport.** The parcel is moved to the partner face, its velocity unchanged. The trajectory continues in a
new zone of the trajectory file.

**Exit.** When no cell holds the parcel, or its face is an outflow or a wall, the parcel leaves the domain and its exit
record is written.

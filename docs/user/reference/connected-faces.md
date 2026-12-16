# Connected Faces & Ghost Nodes

How IGLOO checks the connections between blocks, moves particles across them, shares their deposits, and fills the gas
around the domain for `gas-order = 2`. To set the connections up, read
[Connections & Chimera](../boundaries/connections.md) first.

| Question | Section |
|---|---|
| What does setup check on a 101 or 201 face? | [Block connections](#block-connections-101), [Periodic faces](#periodic-faces-201) |
| What happens where blocks overlap? | [Chimera faces](#chimera-faces-102) |
| Where is a particle looked for after it crosses? | [The particle search](#the-particle-search) |
| What gas does a particle see next to a face? | [The gas ghost ring](#the-gas-ghost-ring) |

## Block connections (`101`) { #block-connections-101 }

**Setup.** IGLOO lists every 101 face cell with its partner cell and checks the pair: the partner block and cell must exist, the partner cell must lie on the partner face, and its 101 record on that face must name this cell and this face — otherwise the run stops (`IGLOO: a 101/201 connection names a block outside the mesh`, `... names a cell outside its block`, `... is not mutual: the partner cell does not name this cell`). On a one-layer (2D) mesh a 101 or 201 record on face 5 or 6 is refused. With `gas-order = 2` the setup also maps the corners of every 101 face cell onto the partner cell's through the orientation integers, and stops the run when a corner does not map onto a corner of the partner cell or the two lie farther apart than a tenth of the shortest edge of the two cells (`IGLOO: 101 orientation disagrees with the partner cells`), or, on a one-layer mesh, when `d12` or `d21` is non-zero (`IGLOO: 101 orientation mixes the slab direction on a one-layer mesh`); a 201 face cell is mapped the same way, its corners compared with the partner's less the periodic offset ([Periodic faces](#periodic-faces-201)).

**Particles.** When a step ends past the face, the cell search looks first in the partner cell the record names, and around it, starting from the point where the step crossed the face (see [The particle search](#the-particle-search)); only if the partner block does not hold the point does it search the current block and then every other block. The containment tests are inclusive, so a conformal interface leaves no gap between the blocks. The index jump (into the cell the record names) runs only when no block contains the point. With `gas-order = 2` the integration step ends at the block face; a single block ends it there only for a parcel whose gas dual cell lies on the block boundary, the only dual cells where the geometric containment is tested (see [Cell-crossing tracking](../../theory/numerics/tracking/following.md#leaving-a-cell)), so for every other parcel the interface is one more crossing of `print-dcell`'s cadence (a row there with `print-dcell = 1`) and, without `print-dcell`, one more segment end (a row there only when the `print-ds` or `print-dtime` limit is reached), and the scatter markers near it keep their times, their interpolated states moving with the step; the source and the eulerian densities are additive over the cut, the eulerian velocity and temperature move at second order in the step (see [What the Gas Receives](../../theory/physics/coupling.md#source-fields)).

**Fields.** The field mollifier smooths across the interface as across an interior face when both faces are normal to the same index direction; an interface whose two faces are normal to different index directions is smoothed with zero flux, and the setup names it with one warning line per face pair (see [Mollification](../../theory/numerics/fields/mollification.md#block-interfaces-and-periodic-faces)). With `gas-order = 2` the two blocks share the dual cells of the face vertices: the ghost nodes of the face sit at the partner cells' centres and hold their gas (see [The gas ghost ring](#the-gas-ghost-ring)), the dual metric is not clipped normal to the face, and a deposit in the dual cell of a face vertex is summed over the blocks that hold the vertex and handed to each block by the octants on its side, so the fields beside the face are those of the same cells as one block (see [What the Gas Receives](../../theory/physics/coupling.md#source-fields)). The setup prints

```
 [IGLOO] gas-order-2 dual across <codes> faces: N vertex classes, M ghost nodes at partner centres
```

`<codes>` the codes of the faces joined (`101`, `201` or `101 and 201`), N the vertices of the 101 and 201 faces (the vertex columns on a one-layer mesh), each counted once over the blocks and periods that hold it, and M the ghost nodes so placed, one per 101 or 201 face cell of every block.

## Periodic faces (`201`) { #periodic-faces-201 }

**Setup and fields.** Every 201 face cell is listed with its partner cell and checked as a 101 cell is ([above](#block-connections-101)): the partner block and cell must exist, lie on the partner face, and carry a 201 record that names this cell and this face — a periodic face whose partner face is not periodic stops the run (`IGLOO: a 101/201 connection is not mutual: the partner cell does not name this cell`). The field mollifier then smooths across the pair as across an interior face, the cells next to the two faces being neighbours (see [Mollification](../../theory/numerics/fields/mollification.md#block-interfaces-and-periodic-faces)). With `gas-order = 2` a 201 pair shares the dual cells of its face vertices as a 101 interface does ([above](#block-connections-101)), across the period: the corners of every 201 face cell are mapped onto the partner cell's through the orientation integers modulo the periodic offset (`IGLOO: 201 orientation disagrees with the partner cells`, `IGLOO: 201 orientation mixes the slab direction on a one-layer mesh`), the ghost nodes of the face sit at the partner cells' centres less the offset, and the fields beside the face are those of the same cells one period away. Verified by `test_bc_families` F8, `test_mollify_blocks` U1d, `test_dual_clip` U3p, the `periodic-y`, `periodic-2d`, `periodic-2d-ord2` and `periodic-2d-ord2-dual` cases, `refuse-periodic-not-mutual`, `refuse-ord2-periodic-orient` and `refuse-ord2-periodic-slab`.

## Chimera faces (`102`) { #chimera-faces-102 }

The [donors](boundary-conditions.md#chimera-donors) of a chimera face come from ATLAS.

IGLOO keeps, for every chimera facelet, the two counts and the layer-1 donors and weights of copy 1
(layer 2 is read and dropped; a facelet whose layer 1 is empty keeps no donor list) and checks the
record: a counts line that is not two non-negative integers, a donor line that is not four integers and
a weight, a donor that is not a cell of another block, a layer-1 list whose weights do not sum to 1
within 1e-6, and a family copy whose counts differ from copy 1's each stop the run at setup. The setup
then prints, when the file holds any chimera, unresolved (100) or header-only 104 facelet,

```
 [IGLOO] chimera facelets: N (M with an empty donor layer, U unresolved (code 100), H header-only 104)
```

counted per facelet (not per family copy).

A particle that leaves a block through a chimera facelet is searched for first in the facelet's layer-1
donor cells, by decreasing weight, then in every block (see [The particle search](#the-particle-search));
one that no block contains leaves the domain there, a rim exit. Under `gas-order = 2` a chimera face's
ghost nodes hold the overlapping block's gas interpolated at the node (see [The gas
ghost ring](#the-gas-ghost-ring)).

**The overlap's deposits.** The gas solver keeps a complete copy of the overlap in each block, so every
copy that covers a location receives the deposits made there. A particle deposits into the block it is
tracked in, in its deposit cell: the geometry cell at `gas-order = 1`, the gas dual cell at `gas-order = 2`
(the union of its octants inside the block). When the file holds a chimera facelet the setup intersects
every deposit cell with the deposit cells of each other block, exactly (each hexahedron as 24 tetrahedra,
each pair of tetrahedra clipped by the other's planes; at gas order 2 octant by octant): a cell that lies
inside the other block (to a relative 10⁻¹²) gives its deposit to the cells it meets there in proportion to
the volumes it shares with them; a cell the other block's boundary cuts gives them only the part of its
deposit made inside the other block — while the particles are tracked, each segment's deposit in such a cell
is split by the fraction of its chord (cell entry to segment end) that lies inside that block. The setup
prints one line per ordered block pair, and a second when a block's boundary cuts cells of the other,

```
 [IGLOO] chimera overlap: N cells of block b covered by block b'
 [IGLOO] chimera overlap: M cells of block b cut by the boundary of block b'
```

and stops on a cell of non-positive volume (`IGLOO: chimera overlap: a cell with a non-positive volume`) or
on a cell that overlaps the cells of a block by more than its volume (`IGLOO: chimera overlap: the cells of
a block overlap each other`). At the end of `solve`, right after the deposits are summed (over the MPI
ranks too) and before the gas-order-2 reduction and the field mollifier, every deposit cell adds the parts
the other blocks' cells gave it, from a copy of the owner-only fields (so a deposit is mirrored once into
each other covering block, never twice): source amounts times the weight, eulerian densities times the
weight and the ratio of the two deposit cells' volumes, so the amount is preserved. Each sweep prints, per
block, what the overlap added to its source beyond its own deposits — the mirrored deposits and, with the
field mollifier on, what its chimera face cells took from the donor halo (below) —

```
 [IGLOO] chimera overlap: block b mirrored source (mass, momentum, energy): ...
```

and keeps it in `mirrored(b)` (mass per material, momentum, energy), valid like `source` between a
`solve` and the next `reset_state`: the once-counted total of an overlapping mesh is the sum over every
block minus the mirrored totals. For a parent solver that sums its own copies of the overlap, the map
keeps per deposit cell `c` of block `b` (numbered `i + (j−1)·Nx + (k−1)·Nx·Ny` over the deposit cells)
`ovl%blk(b)%n(c)`, 1 plus the number of other blocks that cover a part of it, and `ovl%blk(b)%cov(c)`, 1 plus
the fraction of its volume they cover: weighting each cell by `1/cov(c)` counts each deposit once to the
volume split; the sum over the blocks minus the mirrored totals is the exact once-counted total. Verified by
`chimera-2blk` (coincident cells: each block's fields equal the one-block run on its cells; the mirrored
totals), `chimera-2blk-shift-mollify` and `chimera-2blk-shift3` (block 2 shifted by half and by 0.3 of a
cell: the copies against the shifted box run as one block, the mirrored totals against the deposits made
inside the other block, at both gas orders), `chimera-2blk-shift-ord2` and `test_mollify_blocks` (U-X1–U-X7,
U-T′, U-M).

**Smoothing.** The field mollifier crosses a chimera face through a one-cell halo: each facelet with
layer-1 donors takes their weighted value and volume, and its cell takes the interior-face flux against
them; the donors are not debited, so each block's total changes by what its chimera cells took, and that
exchange joins the block's mirrored totals (see
[Mollification](../../theory/numerics/fields/mollification.md#chimera-faces)). Where the overlap's cells
coincide, each block's smoothed fields equal the one-block ones on its cells; where they do not (two
donors per facelet), to the interpolation error of the halo and of the volume split (a deposit taken as
uniform over the cell it is split from). A facelet with an empty layer 1 keeps zero flux. Verified by `chimera-2blk-mollify`, `chimera-2blk-shift-mollify`,
`test_mollify_blocks` (U-M (ii), (iii)) and `test_bc_families` (F6b).

## Cut-overlap faces (`105`, `106`) { #cut-overlap-faces-105-106 }

An owner block H covers part of a block G, and G is cut along H's boundary: every point of the domain belongs to one
cell — a cell of H, an untouched or cut cell of G, or a group. ATLAS's BCB writes the facelets of H on the cut as 105
and the facelets of G inside H as 106, each with the payload of a chimera record (the donor counts of the two ghost
layers, then the donor lines `block i j k weight`, layer 1 first): the donors of a 105 are cells of G (a group's
holder), those of a 106 cells of H or of H's first ghost layer across one face. It writes the cut beside `bc.txt`, in
`INPUT/<prefix>cut.txt`:

```
CUT 1
# a comment line
PAIRS np        then np lines   H G ratio n_coarser
CELLS nc        then nc lines   block i j k class group volume xc yc zc
FACES nf        then nf lines   block d i j k Sx Sy Sz xf yf zf
PIECES npc      then npc lines  Hb Hi Hj Hk Hf Gb Gi Gj Gk Sx Sy Sz xp yp zp
RETIRED nr      then per cell   block i j k nd, and nd lines Hb Hi Hj Hk weight
```

A cell of G is untouched (class 0), cut (1: `volume` its open volume, `(xc, yc, zc)` its open centroid) or retired
(2: wholly inside H). A cut cell with less than half of its volume open is merged with one face neighbour, its
partner: an untouched cell (class 0, its whole volume) or a cut cell with half or more of its volume open (class 1, its
open volume). The two form a group (`group` > 0, ids of the whole file), held by the member with the lower (k, j, i). A face `d i j k` lies between cells `n` and `n + 1` along `d` (`n` the index
written; 0 and N are the block's boundary faces). A piece is the part of one 105 facelet of H inside one cut cell.
A retired cell's donors are cells of H (or of H's first ghost layer across one face) with trilinear weights. The
donors and the pieces of a pair lie in its two blocks: a 105 facelet's donors in G, a 106 facelet's and a retired
cell's in H.

IGLOO reads the 105/106 records as chimera records (copy 1's layer-1 donors kept) and then the cut file, and stops
the setup, with the reason, on: a cut file without 105/106 records or 105/106 records without the cut file; chimera
(102) and cut-overlap records in one file; a version other than `CUT 1`; a line it cannot read; an index out of range;
a cell, face or retired cell listed twice; a class outside 0-2 or a class 0 without a group; a group that is not one
cut cell below half open and one partner (half open or more within 1e-9); a cut cell below half open (beyond 1e-9) in
no group; an open volume outside (0, V] or a partner's volume other than the mesh's (both to 1e-9 relative, V the
cell's volume as IGLOO computes it from the nodes of the gas file: ATLAS's own where the writer keeps 17 significant
digits, as ORION's does; the tolerance also holds nodes of 16 digits up to coordinates 3e5 cells from the origin); a
piece whose cell of G is not cut, whose facelet of H is not a 105, or whose blocks are not a pair; a retired
cell without its RETIRED record or the reverse; a RETIRED donor that is retired, across an edge or a corner of H, or in
a block that does not cut the retired cell's (G's own cells among them); a RETIRED weight outside [0, 1], or weights
not summing to 1 within 1e-12; a retired cell beside a cell that is neither cut nor retired; a 105 facelet on a block
that cuts none or a 106 facelet on a block none cuts (PAIRS); a 105/106 facelet without a layer-1 donor; a 105 or 106
donor that is not a cell of another block; a 105 donor that is retired, a group's member other than its holder, or in
a block the facelet's block does not cut; a 106 donor across an edge or a corner of H, or in a block that does not cut
the facelet's; layer-1 weights of a 105/106 not summing to 1 within 1e-12; an inlet facelet (401-403, 411, 413) on a
retired cell, or on a cut cell whose face is in FACES (an inlet H covers in part). Of FACES
IGLOO keeps only the faces on the blocks' boundaries, for that last check. The setup line

```
 [IGLOO] cut-overlap: <p> pair(s), <n5> owner facelets (105), <n6> cut-block facelets (106), <c> cut cells (<g> groups), <r> retired cells
```

follows. Under `gas-order = 2` the setup then stops (`IGLOO: gas-order 2 on a cut-overlap mesh is not supported by this version`).
Under `gas-order = 1` the parcels are tracked by ownership, a point of G that H covers being H's:

- **The owner rule.** Wherever a cell search places a parcel in a cut or retired cell of G (the end of a step, an
  entry through a connected face, an injection, a birth), IGLOO searches H from the cell's first seed (a cell of H
  behind one of the cut cell's pieces; for a retired cell, its first RETIRED donor) and moves the parcel to the cell of
  H holding the point. A cut cell's point that H does not hold lies in the cell's open part and stays in G. A retired
  cell lies wholly inside H: its point is also searched over all of H, then with the cells' bounding boxes widened,
  and, held by none, goes to the nearest of the cell's seeds (counted below). No parcel stays in a retired cell.
- **In flight.** A step that starts in a cut cell ends where the parcel enters H, on the plane of the nearest piece it
  moves towards, as a step ends on a cell face; the parcel goes on in H from that point.
- **105 and 106.** A parcel leaving H through a 105 facelet continues in G: G is searched from the facelet's first
  layer-1 donor, and the owner rule applies to the cell found; a point G does not hold either is a rim exit. A parcel
  leaving G through a 106 facelet (the owner rule moves it to H before it gets there, so this is a safeguard) is
  placed by the cell search, which tries every block: the cell of H holding it; held by no block, it is lost at the
  facelet (counted below).

Its deposits go to the cell holding the data of the cell it is in (the cell, or its group's holder). When the mesh
is a cut-overlap one, `solve` prints once per sweep, summed over the MPI ranks,

```
 [IGLOO] cut-overlap: <n> entries into an owner block, <m> exits from it, <r> parcels located in a retired cell or handed to H at a 106 facelet, <l> lost at a 106 facelet
```

`<n>` and `<m>` count the steps that take a parcel from G into H and from H into G; `<r>` the retired cells' points
no cell of H held (placed at the nearest seed): the label's "or handed to H at a 106 facelet" counts nothing, a
parcel past a 106 facelet being placed by the cell search or lost; `<l>` the parcels lost past a 106 facelet.
`<r>` and `<l>` are 0 on every verification mesh. The coupler's queries `owner_of`,
`cut_class` and `group_volume` (`IGLOO_Mod_Exchange`) answer for each cell of G the cell holding its data, its class and
the volume its data refer to. Verified by `test_cut_reader`, `test_cut_owner`, the `refuse-cut-*` cases (see
[Contracts](../../vv/contracts.md#refusals)), `cut-box-cross` (a parcel crossing G, H and G again, held to the box as
one block), `cut-box-shift` (H shifted by 0.3 of a cell: the entry inside a cut cell, the shares against Stokes
relaxation), `cut-box-shift-mollify`, `repeat-cut-shift`, `threads-cut-box-shift-mollify` and, in an MPI build,
`mpi-consistency-cut`.

## The particle search

A face cell is connected when its record names where a particle continues: a 101 (or a 103 with a
partner cell) names the partner cell, a 201 the partner cell across the periodic pair, a 102 its layer-1
donor cells, a 105 its first layer-1 donor cell (a cell of the cut block, which is searched from it). When a step ends outside its cell through a connected face cell, the cell search tries the
connected cell first — the partner cell, the partner cell after the periodic transport, or each donor by
decreasing weight — together with its ±1 neighbourhood and a walk from the point where the step crossed
the face. Only when that search fails does it fall back to the cell search of the current block and of
every other block, and only when no block contains the point does the face's own rule apply (the 101
index jump, the 201 transport, an exit).

A particle that leaves the domain through a 100 facelet (ATLAS's unresolved connection: a connection or
chimera facelet that found no partner), through a 102 facelet whose donors and blocks do not hold it or
through a 105 facelet past which no block holds it is a *rim exit*; its exit record is an ordinary one (position, `Af` of the facelet, `bc` = 100 or 102). When the bc file holds
any 101, 103, 201, 102, 105 or 100 facelet, `solve` prints once per sweep, summed over the MPI ranks:

```
 [IGLOO] block changes: N via the connected cell, M via the block sweep, K rim exits; stencil refreshed on a block change at a boundary entry: n
```

N counts the particles placed by the connected-cell search, M the block changes the cell search of the
blocks made instead (none on a conformal or overlapping interface whose records are complete), K the rim
exits, and n the gas stencils re-sought under `gas-order = 2` because the cell search at the entry of a
boundary dual cell found the particle in another block.

## The gas ghost ring

Under `gas-order = 2` each code also sets the **gas** ghost ring, a separate question from what it does to a particle: the dual mesh's boundary row straddles the domain face, so the gas sampled there averages an interior node with a ghost node outside the domain. IGLOO fills that ring once per sweep — a linear extrapolation `2q₁ − q₂` on every face, then the bc-aware corrections below, then the axis override and the edge/corner cascade, then the mirror ghosts of symmetry planes (300); then it sets the ghost nodes of connected faces from the connected block's gas (see [The gas ghost ring](#the-gas-ghost-ring)).

| Code | Ghost nodes |
|---|---|
| `101` | **Interpolated** — the partner block's gas at the ghost node. |
| `201` | **Interpolated**, as 101, at the node's periodic image. |
| `102` | **Interpolated** — the overlapping block's gas at the ghost node. |
| `105`, `106` | — |
| `100` | Linear fill. |
| `300` | **Mirror ghost** — the ghost node is the mirror image of the node one step inside (behind the edge of two planes: the point that puts the centre of the four nodes around the edge on it) and takes the mirrored state, so the sampled `v_n` is 0 over the whole plane and only the velocity along the edge is left on the edge of two planes. Scalars and tangential velocity are even across the plane: where the next node inside lies on the normal (skew below 0.1) the plane takes the value of the fit $a + b\,d^2$ through the two nodes ($d$ the distance from the plane), elsewhere the first node's value. A fitted scalar that is not positive falls back to the first node's value. The nodes on the axis of an axisymmetric mesh keep the axis rule (code 200 below). |
| `200` | Linear fill; a ghost node on the axis is then overridden: the scalars and the axis-parallel velocity take the value on the axis of the fit $a + b\,r^2$ through the first two cells of the index line (the first cell's value where there is no second cell, where the radius does not grow along the line, or where a fitted scalar is not positive), the velocity normal to the axis is zero. |
| `401`–`403`, `411`, `413` | Linear fill. |
| `301` | The code ATLAS writes for a dispersed phase at a `type = wall` patch, and therefore the one a gas-solid wall reaches IGLOO as — keeps the linear fill with the interior partner's normal velocity reflected into the ghost (`v_g·n = −v_i·n`): the sampled `v_n` is 0 at the face centres; a non-positive extrapolated scalar falls back to zero-gradient. |
| all others | Every other code, `400` (the box generators' outlet/side tag) included, keeps the linear fill. |

### At connected faces

Under `gas-order = 2` a particle near a connected face samples a dual cell whose outer nodes are ghost
nodes of the face. Those nodes take the connected block's gas, interpolated where they lie.

**Setup.** For every ghost node of a connected face — the nodes of its plane, edges and corners included
(a node shared by two connected faces belongs to the first, in face order; nodes on the symmetry axis are
left to the axis rule) — IGLOO locates the node in the dual mesh of the connected block: around the
partner cell of a 101 (or a 103 with a partner cell), at the node's periodic image around the partner
cell of a 201, around the layer-1 donors of a 102 by decreasing weight, then over the whole dual mesh.
It keeps the dual cell and the weights of its eight nodes (four on a one-layer mesh): trilinear
(bilinear) shape functions at the node, from the cell extents on a cell aligned with the axes and by
Newton iterations to 1e-14 of the cell diagonal otherwise; a node within 1e-12 of the diagonal from a
node of the connected block takes that node's value outright, so the ghost of a conformal interface
between equal cells is the partner centre's value, bit for bit. At a 101 face the ghost nodes of the face
plane sit at the partner centres whatever the cells (see [Block Connections](#block-connections-101))
and take their values the same way; the edge and corner nodes, placed from them by the ring's own
cascade, are located where they lie. A node no dual cell holds keeps its own fill. The setup prints

```
 [IGLOO] ghost nodes at connected faces: N interpolated, M not covered
```

and, for a 102 node located in a dual cell none of whose nodes is a listed donor or next to one (the
value is interpolated all the same),

```
 [IGLOO] chimera ghost nodes located away from their ATLAS donors: K
```

**Per sweep.** After every block has filled its own ring (linear fill, wall mirrors, axis, edge and
corner cascade, the mirror ghosts of symmetry planes), each located ghost node takes the weighted sum of the connected block's node values,
for density, velocity, temperature, viscosity, conductivity, γ and R. Every value is computed from the
rings as the blocks' own fills left them before any is written, so no block reads another block's
overridden ring and the result does not depend on the order of the blocks. Edge and corner nodes that
also touch a wall (301) then take the wall's mirror again, and those behind a symmetry plane (300) are mirrored again, from the interpolated values. A face whose ring a parent solver provided
for the sweep keeps it (see [Embedding IGLOO](../../development/coupling.md#embedding-igloo)); on a connected face its edge and
corner nodes are still interpolated unless their other face is provided too.

**Accuracy.** A field linear in space is reproduced at every ghost node, whatever the cells on either
side: the node interpolates the connected block's centres and, near its boundary, that block's own
linear fill, exact on a linear field. On a curved field the ghost is second order, like the fill it
replaces: a node between two centres of the other block is off by at most $q h^2/4$ for a field
$q x^2$ ($h$ the spacing there), against $2 q h^2$ for the block's own linear fill; at an interface
between cells of $h$ and $2h$ whose ghost nodes stay where the block's own fill puts them (a 201, a 103
with a partner cell) the ghost of the fine side reads the coarse block's own fill and is off by
$1.25\,q h^2$. The ghost nodes of a 101 face plane are the partner centres and carry their values,
with no interpolation error.

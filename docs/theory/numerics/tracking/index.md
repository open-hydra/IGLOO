# Cell Tracking

A parcel always knows the cell that holds it. After each step IGLOO tests whether the parcel is still inside; when it
is not, it finds the face the parcel crossed and the cell beyond it.

## Is a point inside a cell?

A cell is a hexahedron of 8 nodes and 6 faces. Its faces need not be planar, so each one is split into two triangles:
the cell is bounded by 12 planes. A face rejects a point only when the point lies beyond **both** its triangle planes
by more than the cell's tolerance

$$
\tau = \max\left(10^{-12}\,h,\; 64\,\varepsilon\,L\right),
$$

with $h$ the cell diagonal, $L$ the largest coordinate magnitude of the cell's nodes and $\varepsilon$ the machine
epsilon. The first term scales the test with the cell. The second covers the rounding of a plane distance far from the
origin: with a fixed $10^{-15}$ m, a point on a face shared by two cells 100 m from the origin could lie in neither.

A degenerate triangle (zero area) never rejects a point, so nearly flat cells are not refused by mistake. The 12 planes
of a cell are computed once when a parcel enters it. In 2D the cell is a quadrilateral bounded by its four edges; a
gas dual cell's edge rejects a point only beyond the same tolerance, taken on the quadrilateral's diagonal (the
geometry cells of a 2D mesh keep the exact edges).

## Cell volumes

A cell's volume is the integral of the Jacobian determinant of the trilinear map of its 8 nodes, the volume bounded by
its four-node faces taken as bilinear surfaces, the volume a finite-volume solver gives the same cell:

$$
V = \frac{1}{12}\sum_{d=1}^{3} \mathbf e_d\cdot\left(\mathbf S_d^- + \mathbf S_d^+\right),
$$

with $\mathbf e_d$ the mean of the cell's four edges along index direction $d$ and $\mathbf S_d^\pm$ the cross products
of the diagonals of its two faces normal to $d$ (twice their area vectors), both along $+d$. It is exact on every
cell, twisted faces included, and two cells that share a face share its surface, so the volumes of a block sum to the
volume its boundary faces enclose. IGLOO keeps $|V|$: a left-handed block has positive volumes too, and a flat cell
has volume 0. Only differences of nodes enter, the nodes relative to the first; they are rounded as written even
under a compiler that reassociates (a volatile copy). The volume of the 24 tetrahedra the chimera overlap clips (each
face a fan of four triangles about the mean of its nodes, joined to the mean of the eight) is the same volume.

At the second gas order each cell is split into eight octants, of a node, the midpoints of its three edges, the
centres of its three faces and the cell centre: the images of the eight half-cubes under the same map. Their volumes,
by the same formula, add up to the cell's. The 3-D dual cells take the formula too; a 2-D dual cell is its
quadrilateral's area times the slab thickness.

How a parcel goes from cell to cell: [Following a Parcel](following.md).

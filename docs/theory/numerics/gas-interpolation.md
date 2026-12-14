# Gas-State Interpolation

A parcel sees the gas density, velocity, temperature, viscosity, ratio of heat capacities, gas constant and
conductivity at its position. Two orders are available.

**First order.** The values at the centre of the cell holding the parcel.

**Second order.** The gas lives on a dual mesh whose nodes are the cell centres. In 3D the parcel's local
coordinates $\boldsymbol\xi$ in its dual cell invert the trilinear map $\mathbf x(\boldsymbol\xi)$, and the gas is
interpolated trilinearly; in 2D and on an axisymmetric wedge the map is bilinear, inverted in closed form.

The trilinear inverse is a Newton iteration from the parcel's previous local coordinates, at most 10 steps, stopped
once $\lVert \mathbf{x}(\boldsymbol{\xi}) - \mathbf{p} \rVert < \max(10^{-12} h,\ 64\,\varepsilon L)$, with $h$ the cell
diagonal, $L$ the largest coordinate magnitude of the cell's nodes and $\varepsilon$ the machine epsilon: a tolerance
relative to the cell, and reachable in floating point. $\boldsymbol\xi$ is clamped to $[0,1]^3$. The trilinear map of
a cell far from a parallelepiped folds outside it, where its Jacobian vanishes, and a point near the fold has a second
preimage across it. When the iteration does not converge, or ends at a point where the Jacobian has not the sign it
has at the cell centre, the inverse is sought again from the cell centre, and that solution is kept when it lies in
the cell.

**On a wedge**, the gas lives in the meridian plane: it is sampled at the parcel's $(x, r)$ and its velocity is rotated
to the parcel's azimuth, at both orders.

**The ghost ring.** The dual mesh of a block reaches one node past each boundary face. These ghost nodes are filled
once per sweep:

- by linear extrapolation from the interior, at most faces;
- as the mirror image of the interior, behind a symmetry plane;
- with the reflected normal velocity, at a solid wall;
- with the other block's gas, interpolated at the node by the same weights, at a face connected to another block.

A linear field is then continuous across a block interface whatever the cells on either side
([Connected Faces & Ghost Nodes](../../user/reference/connected-faces.md#the-gas-ghost-ring)). At a conformal
connection the ghost nodes of the face sit at the partner cells' centres, so the dual cells of the face are those of
the two blocks taken as one; their deposits are combined across the face
([Deposits on the Gas Mesh](fields/index.md#block-interfaces)).

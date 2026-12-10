# Placing the Parcels

Parcels are placed once, at setup, for every injection group. Two ways are available
([Placing the parcels](../../../user/configure/injection.md)):

- **On the inlet faces** (the default): parcels are seeded on the boundary faces whose code injects (inlets 401–420,
  and the solid-propellant grains 501–502).
- **At given points**: the input lists each parcel's position, velocity, temperature, mass flow and diameter.

A cell that injects nothing for a family (a zero loading: a 401 of $k_\rho$ = 0, as ATLAS writes it for a phase without
inlet keys at a grain, or a 402/403 of zero flux) keeps no parcel of that family. Every parcel is placed first, so the
diameters drawn for the others are those of a run without the filter; then the parcels of such cells are removed and
the rest renumbered, and the log counts them. A family left without parcels runs empty.

## Placing parcels on the inlet faces

With no spacing and no mass-flow cap, each inlet cell gets **one parcel at its centre** (or every $n$-th cell, with
subsampling). Otherwise the parcels are placed at a **spacing** $R$ chosen per cell:

1. a spacing given for the cell in the inlet table overrides the global one;
2. a cell no larger than the spacing (or with no spacing) gets exactly one centred parcel;
3. with a cap on the mass flow of one parcel, the cell needs at least $N_\mathrm{min}$ parcels, from its mass flux and
   area, and $R = \min(R, d_\mathrm{cell}/N_\mathrm{min})$.

$d_\mathrm{cell}$ is the cell's tangential size along the face. Cells smaller than a set floor are skipped: they are
usually collapsed cells at edges, and would start parcels in ill-conditioned places.

### On a 2D face

A front advances along the face: the next point is where a circle of radius $R$ around the previous one meets the cell
boundary. Single cells get their centred point first; a last pass gives one centred parcel to every inlet cell the
front missed.

### On a 3D face: hexagonal packing

A front spreads over the face from the seeded single cells:

1. Each placed point proposes six neighbours at distance $R$, by turning the point's tangent frame about its cell's
   normal in steps of $\pi/3$. The first point's frame is its cell's first edge; each new point inherits its parent's
   frame projected onto its own cell's plane (or its own cell's first edge where that projection vanishes, at a 90°
   fold between two inlet cells). On a planar face the frame is then the same everywhere, and the points form **one
   hexagonal lattice over the whole face**, whatever the cells' edges do.
2. Each candidate is projected onto its cell's plane and kept if the cell holds it and no placed point lies within
   $R/2$.
3. A last pass gives one centred parcel to every inlet cell the front missed.

### The cell a parcel starts in

A parcel starts in the inlet cell that placed it whenever that cell holds its point (with the cell's tolerance,
[Cell Tracking](../tracking/index.md#is-a-point-inside-a-cell)): a point on an edge two inlet cells share lies in both, and one on the
domain boundary may lie a few rounding units outside. Otherwise the cell search locates it. The parcel takes the
loading, velocity, direction and temperature of the cell it starts in (its diameter was drawn when it was placed). A
parcel whose point no cell holds is not integrated, and the log counts such parcels at every sweep.

## Parcels at given points

The listed positions, velocities, temperatures, mass flows and diameters become the parcels as they are; the cell
search locates each one when its integration starts.

Each parcel then draws its diameter: [Diameter Sampling](sampling.md).

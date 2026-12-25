# Symmetry, Walls & Axisymmetry

## Symmetry (`300`) { #symmetry-300 }

The symmetry BC reflects the particle velocity through the outward face normal:

$$v \;\leftarrow\; v - 2(v\cdot\hat{n})\,\hat{n}$$

A grazing impact ($|v_n|/|v| < 0.02$) slides along the face instead, and the parcel is set back a little inside the
cell. A parcel pressed onto a plane can reflect many times: `graze-standoff`, `corner-clear` and `max-reflections`
control it ([Grazing Reflections](../advanced/reflections.md)).

## Axisymmetry (`200`) { #axisymmetry-200 }

On a mesh that is not an axisymmetric wedge a `200` face is a symmetry plane, whatever its orientation.

Position and velocity are rotated by $\pm\Delta\theta$ about the x-axis to fold the particle back into the wedge sector. `face6` (+k) rotates by $-\Delta\theta$; `face5` (-k) by $+\Delta\theta$. $\Delta\theta$ is the wedge angle, computed from the mesh k-layer geometry.

On axisymmetric (`bcdef` 200) meshes the point-in-cell test carries the azimuth band: an ODE segment ends when the particle reaches a sector plane, exactly as it ends at any other cell face, and the fold then rotates position and velocity by one sector, back into $[-\Delta\theta/2,\,+\Delta\theta/2]$. A segment therefore never sweeps more than one sector — the run reports `wedge sector folds: N (multi-sector: M)` at the end of `solve` whenever a fold happened, and M is zero by construction (a multi-sector fold can only come from an injection station outside the sector). A sector crossing is not a cell crossing: the stuck-in-cell counter ignores it, and with `print-dcell` set no trajectory row is written for it; without it the fold writes two rows at one time, the state before it and after it (see [Trajectories](../reference/output-files.md#trajectories)).

On such a wedge the gas and the deposited fields live in the **meridian plane**, while the particle's state is Cartesian at its own azimuth $\theta$. IGLOO keeps the two frames consistent in both directions: the gas is evaluated at the particle's $(x, r)$ and its velocity rotated to $\theta$ before it enters the ODE, and every vector the particle deposits — the momentum source $\dot m\,(v_\mathrm{in} - v_\mathrm{out})$ per segment and the eulerian moments $\int v\,|v|\,dt$ — is rotated by $-\theta$ about the axis first, so `source.tec` and `euler<fam>.tec` carry (axial, radial, azimuthal) components in every cell. Both are the identity on the meridian plane ($z = 0$). All of this takes the azimuth origin as the **sector centre** — k-planes at $\mp\Delta\theta/2$, the layout MOSE/ATLAS write — and a wedge laid out otherwise (say $[0, \Delta\theta]$) is refused at mesh import rather than run with every vector rotated by $\Delta\theta/2$. The fold, the sampling and the meridian-frame deposits are verified by the `swirl-wedge`, `swirl-wedge-deposit` and `swirl-wedge-spin` cases ([Geometry & Boundaries](../../vv/geometry.md#swirl-wedge)); the off-centre refusal by `infrastructure/refusals/wedge-offcentre`.

In a time-accurate run ([Time-accurate runs](../configure/numerics.md#time-accurate-runs)) a step is not cut at the
sector planes: the step's chord, and the ray of a stage's lookup, are followed through the faces in the order the chord
meets them, in the sector and its rotated images. At a k-plane the rest of the chord, its start the crossing (set back
$10^{-12}$ m inside) and its end, with both velocities, is turned by one sector and the walk goes on in the same cell,
entered through the other k-plane; at a wall off the axis plane the image is taken at the facet the chord meets and the
chord goes on from the plane; at an exit the record's point and angle, the velocity the erosion takes and the cell it
books are those of the crossing the walk meets. The end therefore lies in the sector when the walk ends, its momentum
turned with it; the stage's rates are turned back through the lookup's mirrors and turns to the parcel's own azimuth. A
straight chord sweeps less than $\pi$ of azimuth, so between two mirrors the walk crosses at most $\lceil
\pi/\Delta\theta \rceil + 1$ k-planes (the bound, set at the mesh import; these crossings and the entries after them are
outside the walk's face cap); after three mirrors the walk goes on once more, an exit there recorded as any exit and an
end in a cell kept, and a fourth mirror or a chord past the bound ends the parcel lost (bc 0 in the exit records,
counted in the step's warning). A
lookup goes on in the partner cell past a connection or a periodic face and from the crossing past a mirror; past the
bound, two mirrors or four connection passes it takes the crossing point in the cell at the face ([The end of a
step](../../theory/numerics/time/shared-step.md#the-end-of-a-step)). This is the steady path's order, which ends its
segments at the sector planes and mirrors at the facet crossed. What a stage hands the gas is turned to the meridian
plane at the stage's state, and `parcel_totals` sums the parcels' momenta turned to the meridian plane (axial, radial,
azimuthal). The offer compares a parcel's velocity with its cell's gas velocity turned to its azimuth. A parcel of a
text population file outside the sector is turned into it at the read, with one notice per file; a binary slot outside
it is refused. On a wedge inlet the sites and their points are the steady pinning's, in the meridian plane; a site's
rate is that of its face cell, the sector's share, and the chord of its residence time lies in the meridian plane (the
k-faces ignored). Verified by the cases `step-wedge`, `step-wedge-spin`, `step-wedge-offer`, `step-wedge-pop`,
`step-wedge-wall` and `step-inj-wedge`.

## Walls and outflows

The parcel leaves the domain. Its exit position, speed, impact angle, cell face area and the face's code (`bc`) are recorded in `outloc-<mat>.dat`.

!!! note "Default is wall/outflow"
    Any code that is not in the [table of codes](../boundary-conditions.md#boundary-codes) (e.g. 0, 404–407, 420) is treated as a wall or outflow: the particle is removed from the domain at the crossing point. A steady run that pins parcels at its faces refuses the codes 404–410, 412, 414–420, 501 and 502 at set-up, and a time-accurate run that injects refuses them too ([Inlets](inlets.md)). Code `103` (a connection between blocks of different phases) and `104` (a chimera face between blocks of different phases) are header only in a dispersed-phase file, so a particle leaves the domain there.

!!! note "Walls that erode"
    With `[IGLOO-Erosion]` the parcels that leave through a **301**, **104** or partner-less **103** cell erode
    it ([Wall Erosion](../../theory/physics/erosion.md)); no other code erodes. ATLAS writes a manifold (501) and every
    gas-surface interaction (502–506) as a symmetry (`300`) in a dispersed phase's file — the particle is
    reflected there and nothing erodes — and a solid-propellant grain (502) whose section gives the phase's inlet
    keys as a `401` inlet.

To switch erosion on: [Wall Erosion](../configure/erosion.md).

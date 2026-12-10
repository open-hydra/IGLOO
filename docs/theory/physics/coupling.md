# What the Gas Receives

The parcels give the gas, cell by cell, the mass, momentum and energy they exchange with it: the **source fields**,
the source terms of a two-way coupling. They also leave the averaged state of the particles in each cell, the
**Euler fields** ([Euler Fields](../numerics/fields/euler-fields.md)).

Which fields are written: [Output](../../user/configure/output.md#which-files). A coupled solver reads them through
IGLOO's exchange functions ([Coupling](../../development/coupling.md)). How the deposits are reduced to the cells of
the gas mesh: [Deposits on the Gas Mesh](../numerics/fields/index.md).

## Source fields

Each cell holds the mass source of every material [kg/s], the momentum source [N] and the energy source [W]: rates
over the whole cell, not densities.

For each passage of a parcel through a cell (a **residence**), the cell receives what the parcel carried in minus what
it carried out:

$$
S_\mathrm{mass}(m) \mathrel{+}= \dot{m}_\mathrm{in} - \dot{m}_\mathrm{out}, \qquad
\mathbf{S}_\mathrm{mom} \mathrel{+}= \mathbf{P}_\mathrm{in} - \mathbf{P}_\mathrm{out}, \qquad
S_\mathrm{en} \mathrel{+}= E_\mathrm{in} - E_\mathrm{out},
$$

with $\dot m$ the parcel's mass flow, $\mathbf P = \dot m\,\mathbf v_p$ and $E = \dot m\,(h + |\mathbf{v}_p|^2/2)$, $h$ the
material's specific enthalpy at the parcel's state. For a freezing material $h$ includes the latent heat of fusion
([Solidification](solidification/index.md)), so a freezing parcel deposits the heat it loses on the plateau.

- A material whose parcels keep their mass deposits no mass.
- A drop consumed inside a cell (burnout, or complete evaporation) carries nothing out, so everything it brought in
  is deposited there.
- A KH-RT shed lowers the parent's number rate and starts a child at the shed point. The child's birth flux,
  $\dot m_c\,(1, \mathbf{v}_p, h + |\mathbf{v}_p|^2/2)$, counts as part of what the parent carried out, and the child
  deposits it along its own path: the shed itself gives the gas nothing.
- On an axisymmetric wedge the momentum source is stored in the **meridian frame**: each residence's momentum is
  rotated back to the meridian plane, so every cell holds (axial, radial, azimuthal) components whatever the parcel's
  azimuth ([Symmetry, Walls & Axisymmetry](../../user/boundaries/symmetry-walls.md#axisymmetry-200)).

## Rows of the mass source

The mass source holds one **net** row per material, and further rows only when something needs them. With $\dot n$ a
parcel's number rate:

| Row | Present when | Holds, per cell [kg/s] |
| :--- | :--- | :--- |
| net | always | the mass the material's parcels give the gas, $\dot m_\mathrm{in} - \dot m_\mathrm{out}$ |
| carried in | a material carries another | the carried material deposited on the material's parcels, $\dot n\,(m_\mathrm{ox,out} - m_\mathrm{ox,in})$ per residence |
| carried out | same | the carried material a parcel consumed in the cell gives the gas when it forms no residue, $\dot n\,m_\mathrm{ox}$ at its end |
| processed | a coupler asks for it | the mass $W$ the process (burning, evaporation) takes off the parcels, and $W\mathbf u$, $WT$ |

Only drops that carry a material fill the carried rows. The net row of a carrying material counts both masses: the
metal burnt less the carried material deposited; for a parcel consumed in the cell, everything it carried at cell
entry, less its cap when that becomes a residue ([The burnout residue](combustion/residue.md)). In every
case

$$
S_\mathrm{net} + S_\mathrm{carried\ in} - S_\mathrm{carried\ out}
= \sum_\mathrm{residences} \dot n\,(m_\mathrm{Al,in} - m_\mathrm{Al,out}),
$$

the metal that left the material's parcels in the cell, whatever the share kept. A coupler reads the burn rate from
these three rows ([Energy](combustion/energy.md)).

The processed rows weight the velocity and temperature by the mass processed: over each step, the mass it processed
times the step's mean velocity and temperature. The processed mass is valued at the state of the process, not at the
end of the residence.

What the parcels **absorb** from a donor is kept apart from these rows, per geometry cell and never smoothed, so the
coupler takes from the donor exactly what was absorbed where it offered it
([Coupling](../../development/coupling.md#receiving-mass)).

## The body force

With a body acceleration $\mathbf g$ (gravity), the parcels' momentum and energy change also by the body force's work,
which the gas must not receive. The deposit is corrected so that the gas gets the drag reaction only:

- for parcels of constant mass flow (inert, breaking, freezing), in closed form:
  $\mathbf{P}_\mathrm{in} \mathrel{+}= \dot m\,T_\mathrm{stay}\,\mathbf{g}$ and
  $E_\mathrm{in} \mathrel{+}= \dot m\,\mathbf{g}\cdot(\mathbf{x} - \mathbf{x}_\mathrm{entry})$, with the residence time
  $T_\mathrm{stay}$ and the entry position;
- for parcels whose mass changes, by integrating $J = \int \dot m\,dt$ and $W = \int \dot m\,\mathbf{g}\cdot\mathbf{v}\,dt$
  along the trajectory with the state.

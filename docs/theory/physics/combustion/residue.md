# The Burnout Residue

The carried material is a material of its own: a line of the phase file with no injection groups. It gives the cap
and the residue their density, heat capacity and absolute datum, and its own freezing data. It is never injected; its
parcels are only born, as residues or as the births a coupled solver adds ([Coupling](../../../development/coupling.md)). It
has its own family, after every injected one, and its own particle files.

With the residue on, the cap of a parcel whose metal is gone (at burnout, or when its integration fails) becomes
**one parcel of the carried material**:

- born at the parent's position, velocity, temperature and time (the state of the parent's exit record; after a
  failure the parent first returns to its last accepted step), in the parent's cell, with a birth row in its
  material's trajectory file;
- its mass the cap's, $m_\mathrm{res} = m_\mathrm{ox}$, its diameter $d = (6 m_\mathrm{res}/\pi\rho_\mathrm{ox})^{1/3}$,
  and the parent's number rate (one residue per drop). Given a residue diameter instead, the residue has that
  diameter and the mass flow is kept, $\dot n_\mathrm{res} = \dot n\,m_\mathrm{ox}/(\rho_\mathrm{ox}\pi d^3/6)$: a
  population size the case computes from chamber parameters, as with Hermsen's correlation [Herm81];
- inert, or freezing when its material solidifies: born liquid at or above the melting point, else undercooled, with
  $f = 0$; never solid at birth (unlike an injected drop, [Phases and events](../solidification/index.md#phases-and-events)),
  which would drop its latent heat. One born at or below the nucleation temperature recalesces on its first step,
  its enthalpy kept;
- numbered after the residues of the earlier groups that carry the same material, by its parent's number, whatever
  process integrated the parent.

The residue's birth flux, $\dot n\,m_\mathrm{ox}$ at $c_\mathrm{ox}T + h^\mathrm{off}_\mathrm{ox} + |v|^2/2$, leaves the
gas's books at the parent's end, so its later exchanges telescope against it. When every parent ends inside the
domain,

$$
\sum_\mathrm{cells} \dot w_\mathrm{metal} = \sum_\mathrm{parents}\dot m - \sum_\mathrm{residues}\dot m,
\qquad \dot w_\mathrm{carried} = 0,
$$

and the energy source is the parents' inflow less the residues' outflow on the carried material's datum. With the
residue off the cap goes to the gas where the parcel is consumed; a parcel that leaves the domain carries its cap out.
Every injected material is integrated before the born-only ones, whatever their order in the phase file.

## References

- [Herm81] Hermsen, R. W., "Aluminum Oxide Particle Size for Solid Rocket Motor Performance Prediction," *J.
  Spacecraft Rockets* 18(6):483–490, 1981.

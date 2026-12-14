# The Parcel

A parcel's state is integrated forward in time from its injection to its exit. What the state holds, and the
equations it obeys, depend on the parcel's system ([the eight systems](../index.md#the-eight-systems)).

## The parcel's state

| Symbol | Meaning | Systems |
| :---: | :--- | :--- |
| $\mathbf x$ | position (m) | all |
| $\mathbf v_p$ | velocity (m/s) | all |
| $T_p$ or $h_p$ | temperature (K), or the specific enthalpy when the material's heat capacity varies with temperature (a freezing material keeps the temperature) | all |
| $m$ | the drop's mass (kg); for system 8 the metal's mass $m_\mathrm{Al}$ | 2, 4, 5, 8 |
| $\dot n_p$ | the number rate of the parcel (drops per second) | 3, 4, 7 |
| $f$ | the frozen mass fraction | 6, 7 |
| $m_\mathrm{ox}$ | the carried mass of a burning drop (kg); the parcel's mass is $m_\mathrm{Al} + m_\mathrm{ox}$ | 8 |

When the Eulerian fields of the particles are asked for, the state also integrates the moments these fields are
built from: the arc length $\ell$, and the velocity, energy and mass (or number) along it
([Euler fields](../../numerics/fields/euler-fields.md)). With a body force and the source fields, a parcel whose mass
changes also integrates $\int \dot m\,dt$ and $\int \dot m\,\mathbf g\cdot\mathbf v\,dt$
([Body-force correction](../coupling.md#the-body-force)). None of these changes the motion.

## Motion

All systems move the parcel the same way:

$$
\dot{\mathbf x} = \mathbf v_p, \qquad
\dot{\mathbf v}_p = \frac{\mathbf F_\mathrm{drag}}{m} + \mathbf g_\mathrm{body},
$$

with $\mathbf g_\mathrm{body}$ the uniform body acceleration (gravity), zero by default. The gas feels the drag
reaction only; the body force's work is removed from what the parcels give it
([What the Gas Receives](../coupling.md#the-body-force)).

The heat and mass equations differ between the systems: [The Equations of Each System](systems.md). The drag
force and the convective heat they share: [Exchange with the Gas](../exchange/index.md).

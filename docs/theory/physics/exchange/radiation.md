# Radiation

A material with an emissivity $\varepsilon > 0$ also exchanges heat with the gas by grey-body radiation, in watts:

$$
\dot{Q}_r = \varepsilon\,\sigma\,\pi\,d^2\,\bigl(T_g^4 - T_p^4\bigr), \qquad
\sigma = 5.670374419\times10^{-8}\ \mathrm{W\,m^{-2}\,K^{-4}}
$$

($\sigma$ is CODATA's Stefan–Boltzmann constant). $\pi d^2$ is the whole surface of the sphere, $d$ the particle's
current diameter, $T_p$ its temperature and $T_g$ the gas temperature at the particle
([Gas-state interpolation](../../numerics/gas-interpolation.md)).

**The emissivity** is a constant per material, 0 by default (no exchange), or a table in temperature
([Phase & Material Data](../../../user/phase.md#constants-and-tabulated-properties)). A table is read at the temperature of each radiative term: $T_p$ in the
energy equation (the melting temperature on a freezing plateau), or the surface temperature when the drop has a
temperature profile ([Conduction Inside the Drop](../evaporation/internal-conduction.md)), where the surface balance then
carries $\varepsilon(T_s)$. A value above 1 is cut to 1.

**Where it enters.** $\dot Q_r$ is added to the heat of every system's energy equation
([The Equations of Each System](../governing-equations/systems.md#energy-equation)), after the Stefan-blowing reduction, which does not
scale it, and also where an evaporation model gives a heat of its own (ASM, TC). On a freezing drop it drives the
liquid, the solid and, on the plateau, the frozen fraction ([Solidification](../solidification/index.md)). NoHeat removes the
Nusselt term only and leaves $\dot Q_r$. Where the gas is degenerate (zero viscosity), inert and freezing particles
exchange no heat at all, radiation included.

**The sink.** The particle radiates to, or absorbs from, surroundings at the local gas temperature. This is the
optically thick limit, the radiation field in equilibrium with the local gas: fair inside a hot chamber or nozzle.
What a particle radiates goes into the gas cell it crosses ([What the Gas Receives](../coupling.md#source-fields)),
so the total energy is conserved. In an optically thin plume the particles see surroundings colder than the gas, and
this sink under-estimates the plume's radiative cooling.

**Magnitude.** Against the conduction limit $\mathrm{Nu} = 2$ the ratio
$\dot Q_r/\dot Q = \varepsilon\,\sigma\,d\,(T_g^4 - T_p^4)/\bigl(2\,k_g\,(T_g - T_p)\bigr)$ grows linearly
with the diameter: for alumina at 2300 K in gas at 1500 K ($\varepsilon = 0.8$, $k_g = 0.2$ W/(m K)) it is 1.1 % at
3.5 µm, 6.5 % at 20 µm and 32 % at 100 µm.

**Hydra's Eulerian coupling.** When Hydra asks IGLOO for the drag and heat of a cell's particle state
([Embedding IGLOO](../../../development/coupling.md#embedding-igloo)), the same term is added for each particle of the cell,
with the diameter rebuilt from the particle density and number density, and the emissivity at the cell's mean
particle temperature. It takes the fourth power of the mean temperature, not the mean of $T_p^4$; the latter is the
larger, so a spread of temperatures within a cell makes this branch under-state the particles' emission. The
convective term, linear in $T_p$, has no such gap.

The radiative exchange is checked term by term, in every system and against closed-form cooling histories, with a
constant and a tabulated emissivity: [Heat Transfer V&V](../../../vv/heat.md).

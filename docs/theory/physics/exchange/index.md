# Exchange with the Gas

Every parcel exchanges momentum and heat with the gas around it. The two exchanges share one notation: the slip
Mach and Reynolds numbers, and the Prandtl number of the local gas.

## Drag and heat

Every system shares one drag force and one convective heat flux. With the slip Mach and Reynolds numbers

$$
\mathrm{Ma} = \frac{|\mathbf{v}_g - \mathbf{v}_p|}{\sqrt{\gamma R_g T_g}}, \qquad
\mathrm{Re} = \frac{\rho_g\,|\mathbf{v}_g - \mathbf{v}_p|\,d}{\mu_g},
$$

the drag force is

$$
\mathbf F_\mathrm{drag} = \frac{\pi}{8}\,C_d\,d\,\mathrm{Re}\,\mu_g\,(\mathbf{v}_g - \mathbf{v}_p),
$$

the usual $C_d\,(\pi d^2/4)\,\tfrac{1}{2}\rho_g|\mathbf{v}_g-\mathbf{v}_p|\,(\mathbf{v}_g-\mathbf{v}_p)$ with $\rho_g$ and
the slip speed folded into $\mathrm{Re}$. $C_d$ is the drag law's ([Drag](drag.md)). With the Prandtl number
$\mathrm{Pr} = \mu_g\,\gamma\,R_g/((\gamma-1)\,k_g)$ the convective heat the parcel receives is

$$
\dot Q_c = \mathrm{Nu}\,k_g\,\pi\,d\,(T_g - T_p)
$$

in watts, $\mathrm{Nu}$ the heat law's ([Heat Transfer](heat.md)). A material with an emissivity $\varepsilon$ also
exchanges $\dot Q_r = \varepsilon\,\sigma\,\pi\,d^2\,(T_g^4 - T_p^4)$ by radiation ([Radiation](radiation.md)).
Where the gas viscosity vanishes (a degenerate gas), systems 1, 6 and 7 exchange no heat at all.

The correlations: [Drag](drag.md) and [Heat Transfer](heat.md); the grey-body exchange: [Radiation](radiation.md).
The gas properties are those at the parcel's position ([Gas-State Interpolation](../../numerics/gas-interpolation.md)).

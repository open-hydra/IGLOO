# Direct Law

The direct law burns a drop as Gallier and Godfroy burn their aluminium drops [GG09]: the drop vaporises at its
burning temperature and its vapour burns in the gas around it. This diffusion-limited burning holds for any drop
whose vapour burns in the gas.

## The $d^2$ burn rate

$$
\dot m = \pi\,d\,\frac{k_g}{c_{p,g}}\,\mathrm{Nu}\,\ln(1 + B), \qquad
B = \frac{c_{p,g}\,(T_g - T_p) + Q}{L_v},
$$

with $T_g$ and $k_g$ the gas temperature and conductivity at the parcel, $c_{p,g} = \gamma R/(\gamma - 1)$ from the
local gas, $\mathrm{Nu}$ the heat law's at the parcel's Reynolds, Prandtl and Mach numbers ([Heat Transfer](../exchange/heat.md)),
$Q$ the heat of combustion and $L_v$ the material's latent heat at its burning temperature. $\dot m = 0$ when
$B \le 0$. These are eqs. 4 and 5 of [GG09] at unit Lewis number ($\mu/\mathrm{Pr} = k_g/c_{p,g}$), with
$\mathrm{Nu}$ in place of their Ranz–Marshall bracket $2\,(1 + 0.3\,\mathrm{Re}^{1/2}\mathrm{Pr}^{1/3})$: the
Ranz–Marshall law gives their eq. 4, and with NoHeat ($\mathrm{Nu} = 0$) no drop burns.

## When a drop burns, and its temperature

The drop burns when

$$
T_p \ge T_\mathrm{burn}\,(1 - 10^{-10}) \quad\text{and}\quad d > d_\mathrm{stop},
$$

$T_\mathrm{burn}$ the burning temperature and $d_\mathrm{stop}$ the diameter at which burning stops (none by
default). The factor $1 - 10^{-10}$ keeps a drop held at $T_\mathrm{burn}$ burning through the rounding of its state;
the removal at the burnout mass tests the same temperature. While it burns, the convective and radiative heat feed the
vaporisation only and $dT_p/dt = 0$, as in [GG09] ($\dot Q = \dot m\,L_v$, the drop at its saturation temperature).
The drop keeps the temperature at which it starts burning: about $T_\mathrm{burn}$ for a drop heated up to it, its
injection temperature for one injected above it. No share of the heat of reaction goes to the drop.

Below $T_\mathrm{burn}$, at or below $d_\mathrm{stop}$, or at $B \le 0$, the drop is inert: drag, convective heat and
radiation; it ignites when it reaches $T_\mathrm{burn}$. A drop that reaches $d_\mathrm{stop}$ stays at that diameter,
inert: it is its own residue. Without $d_\mathrm{stop}$ the burning goes on down to the removal mass, and the drop is
handed to the gas ([Burnout](index.md#burnout)).

$Q$ enters $B$ only: none of IGLOO's sources carries the heat of reaction. The mass the drop loses goes to the gas at
the drop's enthalpy and kinetic energy, as an evaporating drop's ([What the Gas Receives](../coupling.md#source-fields)).
The heat of reaction is the gas solver's to release when it burns the vapour.

**The burning temperature** is given in the input, or else is the boiling temperature at one atmosphere: [GG09] hold
their drops at the saturation temperature of aluminium (2791 K, their Table 1). **The latent heat** is the material's,
read once at the burning temperature. $Q = 0$ burns the drop as one that only vaporises at $T_\mathrm{burn}$.

## References

- [GG09] Gallier, S., Godfroy, F., "Aluminum Combustion Driven Instabilities in Solid Rocket Motors," *J. Propuls.
  Power* 25(2):509–521, 2009 (eqs. 4 and 5 p. 510, the burning drop's temperature p. 511).

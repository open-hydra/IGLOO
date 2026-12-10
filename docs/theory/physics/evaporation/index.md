# Evaporation

An evaporating drop loses mass at the rate $\dot m_\mathrm{evap} < 0$ of its evaporation model; its number rate does
not change (evaporation shrinks the drops, not their number). With breakup as well, breakup adds its share at a
constant stream mass ([The Equations of Each System](../governing-equations/systems.md#mass-and-number-rate)). A drop whose mass falls to
$m_b = \min(10^{-6} m_0, 10^{-20}\,\mathrm{kg})$, $m_0$ its reference mass, is consumed and its remnant handed to the
gas ([When a Parcel Ends](../../numerics/time/end.md)).

Five gas-side models give the rate. Four further choices act on every model:

- the **interface**: an equilibrium or a Langmuir–Knudsen non-equilibrium surface;
- **blowing**: the Stefan-flow reduction of the convective heat;
- **liquid conduction**: a uniform temperature inside the drop, or a parabolic profile;
- **boiling**: what happens above the boiling point.

The input: [Evaporation & Boiling](../../../user/configure/evaporation.md) and [Phase & Material Data](../../../user/phase.md#constants-and-tabulated-properties).

The pages of this section:

- [Models](models.md): the five gas-side rates;
- [Interface and Blowing](interface.md): the surface fraction out of equilibrium, and the Stefan-flow reduction of
  the heat;
- [Conduction Inside the Drop](internal-conduction.md): the parabolic temperature profile;
- [Boiling](boiling.md): a superheated drop;
- [The Drop's Energy](energy.md): the latent sink and the enthalpy the vapour carries away.

## Saturation pressure

Every model starts from the gas heat capacity, pressure and molar mass,

$$
c_{p,g} = \frac{\gamma\,R_g}{\gamma - 1}, \qquad
p = \rho_g\,R_g\,T_g, \qquad
M_g = R_u / R_g,
$$

and the saturation pressure at the drop's temperature. By default it is Clausius–Clapeyron's,

$$
p_\mathrm{sat}(T_p) = p_\mathrm{atm}\,\exp\!\left(-\frac{L_v M_v}{R_u}\left(\frac{1}{T_p} - \frac{1}{T_\mathrm{boil}}\right)\right),
$$

with $T_\mathrm{boil}$ the boiling point at one atmosphere. A boiling point $T_b$ given at another pressure $p_B$ defines
the same line through $(T_b, p_B)$; its anchor is moved once at setup,

$$
\frac{1}{T_\mathrm{boil}} = \frac{1}{T_b} + \frac{R_u}{L_v M_v}\,\ln\frac{p_B}{p_\mathrm{atm}},
$$

so that $p_\mathrm{sat}(T_b) = p_B$. A line with no boiling point at one atmosphere ($1/T_\mathrm{boil} \le 0$) is
refused.

A material may instead tabulate $p_\mathrm{sat}(T)$ ([Phase & Property Files](../../../user/reference/phase-format.md#the-property-table)),
linear between its nodes and held at its end values outside the table; $L_v$ then enters only the energy balance, as
the latent sink. When the table also gives $L_v$, $M_v$ and $c_{p,v}$ of the same liquid/vapour pair, $L_v$ and
$c_{p,v}$ are taken at the drop's temperature wherever they enter: the latent sink, the d²-law transfer number $B_T$,
and the vapour heat capacity of ASM and TC.

ATLAS writes the latent heat of a table as $L_v(T) = \Delta h(T)/M_v$, with $\Delta h = h^\circ_v - h^\circ_l$ the enthalpy
difference of the saturation curve's Clausius–Clapeyron extension, so the columns satisfy
$\mathrm{d}\ln p_\mathrm{sat}/\mathrm{d}T = L_v M_v/(R_u T^2)$ on every node: the latent heat the drop pays is then
the slope of the saturation curve it evaporates on.

## The surface state

The equilibrium surface mole and mass fractions, and the Spalding mass-transfer number, are

$$
X_s = \min\!\left(p_\mathrm{sat}/p,\; 1\right), \qquad
Y_s = \frac{X_s\,M_v}{X_s\,M_v + (1-X_s)\,M_g}, \qquad
B_M = \frac{Y_s - Y_\infty}{1 - Y_s}.
$$

$Y_\infty$ is the vapour mass fraction of the gas around the parcel, read from the gas sample when a coupler gives the
species (0 for IGLOO alone), and $M_g$ the molar mass of the gas without its vapour,
$M_g = (M_\mathrm{mix} - X_\infty M_v)/(1 - X_\infty)$ with $X_\infty = Y_\infty M_\mathrm{mix}/M_v$: a gas
saturated at the drop's temperature takes no more vapour.

If $Y_s \le Y_\infty$ or $B_M \le 0$ the drop does not evaporate: $\dot m = 0$. The interface model may lower $X_s$
before the rate is evaluated ([Interface models](interface.md#interface-models)).

**The boiling clamp.** At or above the boiling point at the gas pressure ($p_\mathrm{sat} \ge p$) the surface is
saturated vapour. $X_s$ is then held at $1 - \varepsilon$, $\varepsilon = 10^{-12}$, not at 1: at $X_s = 1$,
$Y_s = 1$ and $B_M = \infty$, and the rate would be infinite or undefined. Every gas-side model shares this clamp,
Tonini–Cossali included. It keeps the rate finite but does not model boiling: its rate follows from $\varepsilon$
($B_M = 6.2\cdot10^{11}$, $\ln(1 + B_M) = 27.2$ for water in air), not from the heat the drop receives. The
Zuo–Gomes–Rutland branch replaces it in that regime ([Boiling of a superheated droplet](boiling.md)).

## V&V

The rates of the d²-law, LK and TC against independent kernels, every model end to end, the blowing factor, the
temperature profile, the boiling branch, and the Langmuir–Knudsen depression against MHB98's Fig. 7(a):
[Evaporation & Boiling](../../../vv/evaporation.md).

# Boiling

With the Zuo–Gomes–Rutland branch (ZGR) a drop boils when its mean temperature is at or above the boiling temperature
at the local gas pressure, $\bar T \ge T_B(p)$, $p = \rho_g R_g T_g$ (Zuo, Gomes and Rutland 2000; the boiling
heat-transfer coefficient as OpenFOAM's `liquidEvaporationBoil` takes it). $T_B(p)$ inverts Clausius–Clapeyron,

$$
T_B = \left(\frac{1}{T_\mathrm{boil}} - \frac{R_u}{L_v M_v}\ln\frac{p}{p_\mathrm{atm}}\right)^{-1},
$$

or the tabulated saturation curve (by bisection on its linear interpolant: a curve below $p$ at its last node has no
boiling regime, one at or above $p$ at its first node gives $T_B = T_\mathrm{min}$). A drop reaches the regime
superheated: injected above $T_B$, or carried into a lower pressure. Heated from below, the latent sink holds it under
$T_B$. Below $T_B$ the gas-side model runs as under the clamp.

In the regime the surface sits at $T_B$ and the vapour leaves there. With $\Delta T = \bar T - T_B$ and the floor
$\Delta T_f = \max(\Delta T, 0.5\ \mathrm{K})$, the flash fed by the superheat is

$$
G_f = \frac{\alpha_s\,\Delta T_f\,\pi d^2}{L_v}, \qquad
\alpha_s = \begin{cases}
760\,\Delta T_f^{0.26} & \Delta T_f < 5\ \mathrm{K}\\
27\,\Delta T_f^{2.33} & 5 \le \Delta T_f < 25\ \mathrm{K}\\
13800\,\Delta T_f^{0.39} & \Delta T_f \ge 25\ \mathrm{K}
\end{cases}
\quad [\mathrm{W\,m^{-2}\,K^{-1}}],
$$

and, for a drop with a parabolic profile, the conduction $G_f = 10\pi\,k_l\,d\,\Delta T_f/L_v$ ($\chi = 1$; $k_l$ at
$\bar T$). The gas heat reaches the surface through the film blown by the vapour:

$$
A = \frac{c_{p,g}(T_g - T_B)}{L_v}, \qquad
T_f = T_B + \frac{T_g - T_B}{3}, \qquad
k_f = k_g\left(\frac{T_f}{T_g}\right)^{0.7}, \qquad
B = \frac{\pi\,k_f\,d\,\mathrm{Nu}}{c_{p,g}},
$$

with $\mathrm{Nu}$ the heat law's. The heat-fed rate $G$ solves

$$
G\left(1 + \frac{G_f}{G}\right) = B\,\ln\!\left(1 + A\left(1 + \frac{G_f}{G}\right)\right)
\qquad (G = 0 \text{ for } A \le 0),
$$

whose one root is found by Brent's method in $\ln(G_f/G)$ on $[-60, 60]$. With the total efflux $S = G + G_f$,

$$
\dot Q_s = \frac{S\,c_{p,g}\,(T_g - T_B)}{e^{S/B} - 1}, \qquad \dot m = -S,
$$

$\dot Q_s$ the heat conducted to the surface. For $A > 0$ it equals $G\,L_v$: the gas heat goes into $G$, the superheat
into $G_f$. For $A < 0$ (a gas colder than $T_B$) it stays negative: the boiling surface loses heat through the blown
film. At $T_g = T_B$ it is 0, the adiabatic flash. $L_v$ and the radiative exchange are taken at $T_B$; the interface
and blowing models do not act in the regime. The energy equation carries the vapour leaving at $T_B$
([The Drop's Energy](energy.md)); at a constant $c$ and without radiation (the second form for $A \ge 0$),

$$
m\,c\,\frac{d\bar T}{dt} = \dot Q_s - S\,(L_v - c\,\Delta T) = -G_f\,(L_v - c\,\Delta T) + G\,c\,\Delta T .
$$

At $A = 0$, $m\,(L_v - c\,\Delta T)$ is conserved whatever $\alpha_s$: shedding a superheat $\Delta T_0$ down to $T_B$
costs the fraction $c\,\Delta T_0/L_v$ of the mass. At $A > 0$ the heat-fed vapour, leaving at $T_B$ below the mean,
raises the mean by $G\,c\,\Delta T$. $G$ scales with $d$ and $G_f$ with $d^2$, so on a small drop this term can balance
the flash and hold the drop above $T_B$ until it is consumed. $\alpha_s$ jumps at 5 K and 25 K (−0.59 % and −0.80 %),
and the rate jumps at $\bar T = T_B$ between the gas-side model and the branch; the integrator meets each jump by
rejecting steps.

# Conduction Inside the Drop

With a **uniform temperature** (ITC, infinite thermal conductivity, the default) every gas-side quantity is taken at
the drop's temperature $T_p$.

With a **parabolic profile** (P2T, Dombrovsky and Sazhin 2003) the liquid temperature varies with the radius,
$R = d/2$:

$$
T(r) = T_c + (T_s - T_c)\left(\frac{r}{R}\right)^2, \qquad
\bar T = \frac{2\,T_c + 3\,T_s}{5}.
$$

The state is the mean temperature $\bar T$ (the mean enthalpy when $c_p$ varies). The heat the liquid conducts inward
at the surface, $\pi d^2\,k_\mathrm{eff}\,\partial T/\partial r|_R$ with $\partial T/\partial r|_R = 2(T_s - T_c)/R$, is
the heat the surface absorbs, which fixes the surface temperature:

$$
T_s - \bar T = \frac{\dot Q_\mathrm{net}(T_s)}{10\pi\,k_\mathrm{eff}\,d}, \qquad
\dot Q_\mathrm{net}(T_s) = \dot Q_g(T_s) + \dot Q_r(T_s) + \dot m(T_s)\,L_v(T_s).
$$

$\dot Q_g$ is the convective heat at the surface, $\pi d\,k_g\,\mathrm{Nu}\,(T_g - T_s)$ (times $f_2$ with blowing), or
the model's own heat for ASM and TC; $\dot Q_r$ is the radiative exchange and $\dot m \le 0$ the model's rate at the
surface state. Every gas-side quantity takes $T_s$: the saturation pressure, the clamp, $Y_s$ and $B_M$, the Knudsen
length, the d²-law's $B_T$, the film temperature of CEM-B, the heats of ASM and TC, the convective heat, the drag laws'
temperature ratio, a tabulated $L_v$ and $c_{p,v}$, and the radiative exchange (with $\varepsilon(T_s)$ when it is
tabulated). The density, diameter, heat capacity, liquid conductivity and the reported temperature stay at $\bar T$.

The effective conductivity $k_\mathrm{eff} = \chi\,k_l$ accounts for the circulation inside a drop in a slip flow
(Abramzon and Sirignano 1989, eqs. 30, 32, 39):

$$
U_s = \frac{12.69}{32}\,\lvert\Delta U\rvert\,\frac{\mu_g}{\mu_l}\,\frac{\mathrm{Re}^{1/3}}{1 + B_M},
\qquad
\mathrm{Pe}_L = \frac{U_s\,d\,\rho_l\,c_l}{k_l},
\qquad
\chi = 1.86 + 0.86\,\tanh\!\left[2.245\,\log_{10}\frac{\mathrm{Pe}_L}{30}\right],
$$

with $\chi = 1$ at $\mathrm{Pe}_L = 0$ (no slip: the conduction limit), $c_l$ the liquid heat capacity and $B_M$ the
model's Spalding number. $\mu_l$ is taken at the surface temperature, as Abramzon and Sirignano evaluate it (1989,
p. 1613), so with a tabulated viscosity $U_s$, $\mathrm{Pe}_L$ and $k_\mathrm{eff}$ follow each trial $T_s$; $k_l$, $c_l$
and $B_M$ stay at $\bar T$, and so does the viscosity of the drop's breakup. For $k_l$ this is IGLOO's choice: no
published source states the temperature of the liquid conductivity in the parabolic profile.

The surface equation is solved at every evaluation, by Brent's method between $\bar T$ and
$T_1 = \bar T + \dot Q_\mathrm{net}(\bar T)/(10\pi k_\mathrm{eff}(\bar T)\, d)$ ($T_1$ clipped to
$[\max(1\ \mathrm{K}, T_\mathrm{min} - 1), \max(T_g, T_\mathrm{max})]$, $T_\mathrm{min}$ and $T_\mathrm{max}$ the
property table's range). When the two ends do not bracket the root, the bracket is widened to $T_g$ (a heated drop) or
to its low end (a cooled one). The solve stops when the bracket is below $4\varepsilon\,T_s$ or the residual below
$4\varepsilon\,\bar T$, within 100 evaluations; a bracket that still fails rejects the step. The solve never falls back
to $\bar T$.

At $\mathrm{Re} = 0$ and $\dot m = 0$ ($\mathrm{Nu} = 2$, $\chi = 1$) the solution is closed:
$T_s = (5\bar T + \zeta T_g)/(5 + \zeta)$ with $\zeta = \mathrm{Nu}\,k_g/(2k_l)$, and $\bar T$ relaxes exponentially
with the time constant $\tau_\mathrm{ITC}\,(1 + \zeta/5)$.

**Accuracy.** With $\chi = 1$, $\zeta$ is the drop's Biot number $hR/k_l$, $h = \mathrm{Nu}\,k_g/d$. Against the exact
transient conduction in a sphere with a convective boundary (the series solution, roots of
$1 - \lambda\cot\lambda = \zeta$), the parabolic mean temperature is off by at most $1.5\cdot10^{-4}$ ($\zeta = 0.1$),
$7.7\cdot10^{-3}$ ($\zeta = 1$) and $2.6\cdot10^{-2}$ ($\zeta = 2.6$) of the initial temperature difference, at the
short times $\mathrm{Fo} = \alpha_l t/R^2 < 0.2$ before the conduction front reaches the centre. Later the parabolic mean
decays at the rate $15\zeta/(5 + \zeta)$ instead of the exact $\lambda_1^2$: 1.3 % faster at $\zeta = 1$, 6.1 % faster
at $\zeta = 2.6$. For a water drop in air at $\mathrm{Nu} = 2$, $\zeta = 0.04$.

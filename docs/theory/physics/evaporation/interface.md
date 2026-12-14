# Interface and Blowing

Two choices act on every evaporation model: how the surface vapour fraction is closed, and whether the vapour
blown off the drop reduces the heat that reaches it.

## Interface models

The gas-side models take the surface vapour fraction as input. The interface model decides how it is closed.

### VLE (default)

Vapour–liquid equilibrium: $X_s = \min(p_\mathrm{sat}/p, 1)$, as in [The surface state](index.md#the-surface-state).

### LK — Langmuir–Knudsen non-equilibrium

Miller, Harstad and Bellan (1998), model M2. On small, fast-evaporating drops the interface departs from
equilibrium: the surface mole fraction is lowered by the evaporation velocity across a Knudsen layer of thickness
$L_K$,

$$
X_s^\mathrm{neq} = X_s^\mathrm{eq} - \frac{2\,L_K}{d}\,\beta, \qquad
L_K = \frac{\mu_g\,\sqrt{2\pi\,T_p\,R_u/M_v}}{\alpha_e\,\mathrm{Sc}\,p}, \qquad
\beta = -\frac{\dot{m}\,\mathrm{Pr}}{2\pi\,\mu_g\,d},
$$

the last the mass-free form of $\beta = -\tfrac{3}{2}\mathrm{Pr}\,\tau_d\,\dot{m}/m$ with $\tau_d/m = 1/(3\pi\mu_g d)$.
$\alpha_e$ is the accommodation coefficient (1 by default).

$\beta$ depends on $\dot m$, so the rate is a fixed point. It is found by Picard iteration from the equilibrium rate
(a plain update while it contracts, a damped half-step when it does not; relative tolerance $10^{-12}$, at most 30
passes). On small drops (below about 100 nm for water at one atmosphere) the map stops contracting; the fixed point is
then bisected on $x = -\dot{m} \in [0, -\dot{m}_{eq}]$: $h(x) = -\dot{m}(X_s(x)) - x$ decreases in $x$ ($X_s$ falls as
$x$ grows, and every gas-side rate rises with $X_s$), from $h(0) \ge 0$ to $h(-\dot{m}_{eq}) \le 0$, and the bisection
stops at a relative $10^{-12}$ of the root. Should the bracket fail or the bisection reach 200 passes, the rate is the
bracket's best estimate, and the run log counts these parcels once per material.

The correction vanishes as $p\,d \to \infty$ or $\alpha_e \to \infty$, which recovers VLE. The d²-law never uses
$X_s$, so LK has no effect on it, and the combination is refused.

## Stefan-blowing heat reduction

The outward flow of vapour thickens the thermal boundary layer and reduces the convective heat that reaches the drop.
With blowing on, the convective heat is multiplied by

$$
f_2 = \frac{\beta}{e^{\beta} - 1}, \qquad
\beta = -\tfrac{3}{2}\,\mathrm{Pr}\,\tau_d\,\frac{\dot m}{m}, \qquad
\tau_d = \frac{\rho_p d^2}{18\mu_g}
$$

(MHB98 eqs. 17–19). The factor applies to the convective term only, never to the latent sink $\dot m L_v$ or to the
radiative exchange. It is skipped when the evaporation model already gives a blowing-corrected heat of its own
(ASM's $1/B_T$, TC's $1/(e^{\chi}-1)$), so the two reductions never compound. It is off by default because it changes
every evaporating case; $f_2$ can reach 0.4 for a decane drop in hot gas.

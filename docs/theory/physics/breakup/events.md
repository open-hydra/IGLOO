# Event-Based Models

TAB and ETAB change the parcel at a discrete instant, between two integration steps: they set a new diameter and
scale the number rate so that the stream mass is kept. They add no equation.

## TAB — Taylor Analogy Breakup

Constants: $C_k$, $C_d$, the critical Weber number, the product law and its spread $n$.

Models the droplet as a forced, damped oscillator for the non-dimensional deformation $y$
(O'Rourke & Amsden 1987), integrated in closed form over each accepted ODE step:

$$
y(t) = y_\mathrm{eq} + e^{-t/t_d}
  \!\left[(y_0 - y_\mathrm{eq})\cos\omega t
  + \frac{(y_0 - y_\mathrm{eq})/t_d + \dot{y}_0}{\omega}\sin\omega t\right]
$$

with the paper's constants $C_k = 8$, $C_d = 5$, $C_f = 1/3$,
$C_b = 1/2$ and $K = 10/3$.  Breakup is detected when $|y| > 1$ within the current
step.  At breakup the product radius is drawn from the mass distribution of a chi-square
(the exponential law of O'Rourke and Amsden's KIVA-II implementation) or a
Rosin–Rammler (the default) size law whose Sauter radius is the $r_s$ of energy
conservation.  Both are drawn inside $[0.01\,r_s, r)$: the Rosin–Rammler scale is iterated so
that the truncated law keeps $r_s$; the chi-square law has $r_s$ untruncated and keeps the
Sauter radius of the window, at least $0.946\,r_s$ (at $r/r_s = 7/3$, its smallest value).  The
parcel keeps its mass, so the drops it represents follow the size law.

---

## ETAB — Enhanced TAB

Constants: $k_1$, $k_2$, the critical and the transition Weber numbers, $C_k$, $C_d$.

ETAB (Tanner 1997) keeps the TAB oscillator for the breakup *time* and replaces the
stochastic product sizing with a deterministic exponential cascade driven by a
Weber-dependent breakup rate $K_\mathrm{br}$:

$$
\frac{K_\mathrm{br}}{\omega} = \begin{cases}
k_1\,(A_{We}\,\mathrm{We}^4 + 1) & \mathrm{We} \le \mathrm{We}_\mathrm{trans} \quad\text{(bag)} \\[4pt]
k_2\,\sqrt{\mathrm{We}} & \mathrm{We} > \mathrm{We}_\mathrm{trans} \quad\text{(stripping)}
\end{cases}
$$

with $A_{We} = (k_2\sqrt{\mathrm{We}_\mathrm{trans}}/k_1 - 1)/\mathrm{We}_\mathrm{trans}^4$
chosen so that $K_\mathrm{br}$ is continuous at the transition.  The product radius is

$$
r_\mathrm{child} = r\,\exp\!\left(-\frac{K_\mathrm{br}}{\omega}\,\arccos\!\left(1 - \frac{1}{\mathrm{We}_\mathrm{cr}}\right)\right)
$$

and the product drops receive a velocity kick normal to the path,
$v_\perp = A\,\dot x$ (Tanner 1997, eqs. 8–10), at a random azimuth, added to the parcel velocity once, at the event.  The parcel count is rescaled to conserve mass; no child parcel is created.

# Diameter Sampling

Once every position is placed, each parcel draws its diameter from three properties of its inlet cell: a radius $r_p$,
a width $\sigma_p$ and a law ([Injection patches](../../../user/boundaries/inlets.md)).

| Law | Parameters | Cumulative distribution of the injected diameter $d$ |
| :--- | :--- | :--- |
| Dirac | $2r_p$ (also every law with $\sigma_p \le 0$) | a step at $2r_p$; no draw |
| Normal | $\mu = 2r_p$, $\sigma = \sigma_p$ | truncated to $d > 0$ by rejection: $\dfrac{\Phi((d-\mu)/\sigma) - \Phi(-\mu/\sigma)}{1 - \Phi(-\mu/\sigma)}$ |
| LogNormal | mean $\mu = 2r_p$, standard deviation $\sigma_p$ | $\Phi\big((\ln d - m)/s\big)$, $s^2 = \ln(1 + \sigma_p^2/\mu^2)$, $m = \ln\mu - s^2/2$ |
| Rosin–Rammler | $x_0 = 2r_p$, $n = \sigma_p$ | $1 - \exp\big(-(d/x_0)^n\big)$ |
| size-distribution file | radii $r_k$, mass fractions $w_k$ (normalised) | piecewise linear through the class edges $e_k$ (mid-points between radii, the end classes extended by half a spacing, doubled to diameters): $F(e_k) = \sum_{j \le k} w_j$; one row is a Dirac at $2r_1$ |

**What a law describes.** In one inlet cell every parcel carries the same mass flow, $\dot m_\mathrm{cell}/N_\mathrm{inj}$,
whatever diameter it drew, and its number rate is $\dot m/m$ with $m = \pi\rho_p d^3/6$. The sampled law $f(d)$ is
therefore the distribution of the injected **mass flow** over the diameter, and the number of particles goes as
$f(d)/d^3$ (normalised). That is why a size-distribution file lists mass fractions. (TAB's Rosin–Rammler product size
is a number distribution, a different object.)

**Random stream.** The draws come from the compiler's random generator, seeded from the run's seed (42 by default) just
before the parcels are placed, and consumed in placing order. Placing is serial and repeated identically on every
process, so the diameters do not depend on the thread or process count; they do depend on the compiler. The draw is
made once: every sweep injects the same diameters. Draws made during the integration (TAB and ETAB) come from each
parcel's own stream ([New parcels](../../physics/breakup/index.md#new-parcels)).

The laws are checked with $10^5$ draws each, and end to end with 20 000 injected parcels, against the
Kolmogorov–Smirnov and Anderson–Darling statistics at $\alpha = 10^{-3}$: [Injection V&V](../../../vv/injection.md).

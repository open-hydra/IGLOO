# Carried Material

A burning drop forms a product. Part of it leaves with the flame; part may gather on the drop and stay there. IGLOO
calls what stays the **carried material**: the parcel then holds two masses, its own and the carried one.

| Symbol | Meaning |
| :---: | :--- |
| $\nu$ | the yield: kg of product formed per kg of the drop's own material burnt |
| $\xi$ | the share of that product the drop keeps: a constant, or [Gallier's deposition law](carried.md#galliers-deposition-law) |

The case in view is an aluminium drop and its alumina cap: liquid alumina gathers on the drop as one lobe and hides
part of the burning surface [Liu21], [Gal21]. For aluminium $\nu = M_{\mathrm{Al_2O_3}}/(2\,M_\mathrm{Al}) = 1.889441$.
The yield is a property of the chemistry, so it comes with the input, never from the code. The equations below use
the aluminium names: the metal for the drop's own material, the oxide (or the cap) for the carried one.

The state holds the temperature, the metal's mass $m_\mathrm{Al}$ and the carried mass $m_\mathrm{ox}$:

$$
\dot m_\mathrm{Al} = B(T, d_\mathrm{Al})\,F(f_\mathrm{ox})\,c(\xi, \nu, n), \qquad
\dot m_\mathrm{ox} = -\xi\,\nu\,\dot m_\mathrm{Al}.
$$

$B$ is Beckstead's rate on the metal's diameter $d_\mathrm{Al} = (6 m_\mathrm{Al}/\pi\rho_\mathrm{Al})^{1/3}$ (inert
below $T_\mathrm{ign}$), $f_\mathrm{ox} = m_\mathrm{ox}/m$ the cap's mass fraction, $m = m_\mathrm{Al} + m_\mathrm{ox}$,
$F$ the [exposed-surface factor](carried.md#the-exposed-surface-factor-f) and $c$ the [stretch](carried.md#the-stretch-c). The cap keeps
the fraction $\xi$ of the oxide formed; the gas receives $-(1 - \xi\nu)\,\dot m_\mathrm{Al}$ per drop. Drag, convective
heat and radiation act on the **equal-volume sphere** of metal and cap,

$$
d = \left[\frac{6}{\pi}\left(\frac{m_\mathrm{Al}}{\rho_\mathrm{Al}} + \frac{m_\mathrm{ox}}{\rho_\mathrm{ox}}\right)\right]^{1/3},
$$

as the rocket-motor codes treat a burning drop with its oxide, and the heat balance carries both heat capacities:

$$
(m_\mathrm{Al}\,c_\mathrm{Al} + m_\mathrm{ox}\,c_\mathrm{ox})\,\frac{dT}{dt}
= \dot Q_c(d, T) + \dot Q_r(d, T) + \beta_\mathrm{part}\,q_\mathrm{comb}\,|\dot m_\mathrm{Al}|.
$$

$\rho_\mathrm{ox}$, $c_\mathrm{ox}$ and the cap's enthalpy datum are those of the carried material
([The burnout residue](residue.md)). Heat capacities and densities are constant here.

## The exposed-surface factor $F$

Gallier et al. [Gal21] give the exact shape of a metal drop of radius $R_\mathrm{Al}$ carrying its oxide as one lobe,
on a circle at the angle $\alpha$. From the surface tensions of the metal, the oxide and their interface they derive
$\cos\theta_1$, $\cos\theta_2$ (their eqs. 9, 10) and $\delta = \theta_1 + \theta_2 - \pi$, the volumes
$V_\mathrm{Al} = \tfrac{\pi}{3}R_\mathrm{Al}^3 g(\alpha)$ and $V_\mathrm{ox} = \tfrac{\pi}{3}R_\mathrm{Al}^3 h(\alpha)$
(eqs. 12, 13), and the metal's free surface $S_\mathrm{Al} = 2\pi R_\mathrm{Al}^2(1 + \sin\alpha)$ (eq. 14). The factor
is that surface over the surface of the metal's own sphere:

$$
F = \frac{S_\mathrm{Al}}{\pi d_\mathrm{Al}^2} = \frac{2\,(1 + \sin\alpha)}{(2g)^{2/3}}, \qquad
f_\mathrm{ox}(\alpha) = \frac{\rho_\mathrm{ox}^G\,h}{\rho_\mathrm{Al}^G\,g + \rho_\mathrm{ox}^G\,h},
$$

with Gallier's densities and surface tensions (their p. 5) at the lobe temperature 2570 K, the burning surface's
temperature in their 1 atm runs. $f_\mathrm{ox}$ falls monotonically from 1 at the pole $\alpha = \delta - \pi/2$ to 0
at $\alpha = \pi/2$, so $F(f_\mathrm{ox})$ is one-valued: $F(0) = 1$ (a bare sphere), $F(1) = 0.312382$, and
$F$ = 0.983, 0.926, 0.848, 0.776, 0.562, 0.417 at $f_\mathrm{ox}$ = 0.01, 0.1, 0.3, 0.5, 0.9, 0.99. The limit is
positive, so a capped parcel still burns out.

$F$ is tabulated once per run at 513 nodes uniform in $\alpha$ and interpolated linearly in
$u = (1 - f_\mathrm{ox})^{1/3}$, in which it is smooth at both ends: within $1.7\times10^{-6}$ of the exact factor.
Gallier's densities enter $F$ only; the parcel's mass and diameter use the materials' own densities.

## The stretch $c$

$F < 1$ slows the burn, so Beckstead's $K$ alone would no longer give his burn time. With $s = (d_\mathrm{Al}/d_0)^n$,
$m_\mathrm{Al} = m_0\,s^{3/n}$ and $m_\mathrm{ox} = \xi\nu(m_0 - m_\mathrm{Al})$,

$$
\frac{ds}{dt} = -\frac{K_\mathrm{eff}\,c\,F(f_\mathrm{ox}(s))}{d_0^n}
\quad\Rightarrow\quad
c(\xi, n) = \int_0^1 \frac{ds}{F(f_\mathrm{ox}(s))}
$$

keeps $t_b = d_0^n/K_\mathrm{eff}$ at every size: the metal burns faster than Beckstead's law while the cap is small and
slower once it is large; the burn time and the residue's mass do not change. Holding the burn time on Beckstead's
correlation is IGLOO's rule, not Gallier's: their 0-D model has no stretch, and there the lobe lengthens the burn of a
70 µm drop by about 27 % (their Table 3). $c$ is computed once at setup (midpoint rule on 4096 cells) and printed:
$c$ = 1.305, 1.398, 1.547 at $\xi$ = 0.1, 0.2, 0.5 ($n = 1.8$). Without an initial cap, at every state
$m_\mathrm{ox} = \xi\nu(m_0 - m_\mathrm{Al})$ and $m/m_0 = s^{3/n} + \xi\nu(1 - s^{3/n})$.

## Carried material at injection

A particle may carry oxide from the start: $x_0 = m_\mathrm{ox}/(m_\mathrm{Al} + m_\mathrm{ox})$ of the injected
particle, in $[0, 1)$. The inlet's loading and size then describe the **whole particle**, metal and oxide, and its
diameter $d_{p0}$ is the equal-volume sphere of both:

$$
m_{p0} = \frac{\pi d_{p0}^3/6}{(1 - x_0)/\rho_\mathrm{Al} + x_0/\rho_\mathrm{ox}}, \qquad
m_\mathrm{Al0} = (1 - x_0)\,m_{p0}, \qquad m_\mathrm{ox0} = x_0\,m_{p0}, \qquad
d_\mathrm{Al0} = \left(\frac{6\,m_\mathrm{Al0}}{\pi\rho_\mathrm{Al}}\right)^{1/3},
$$

and the stream's number rate is $\dot m/m_{p0}$. The cap grows from $m_\mathrm{ox0}$,
$m_\mathrm{ox} = m_\mathrm{ox0} + \xi\nu(m_\mathrm{Al0} - m_\mathrm{Al})$. With $s = (d_\mathrm{Al}/d_\mathrm{Al0})^n$ and
$r_0 = x_0/(1 - x_0)$,

$$
f_\mathrm{ox}(s; x_0) = \frac{r_0 + \xi\nu(1 - s^{3/n})}{s^{3/n} + r_0 + \xi\nu(1 - s^{3/n})}, \qquad
c(\xi, n, x_0) = \left(\frac{d_\mathrm{Al0}}{d_{p0}}\right)^n \int_0^1 \frac{ds}{F(f_\mathrm{ox}(s; x_0))},
$$

so the particle burns out in Beckstead's time for its injected diameter, $t_b = d_{p0}^n/K_\mathrm{eff}$, whatever $x_0$.
The initial oxide shows in the residue, $m_\mathrm{res} = m_\mathrm{ox0} + \xi\nu(m_\mathrm{Al0} - m_\mathrm{Al,b})$, not in
the burn time: $c$ = 1.395, 1.388, 1.379 at $x_0$ = 0.05, 0.10, 0.15 ($\xi = 0.2$, $n = 1.8$). The parcel enters the
gas's books with $\dot m\,(h_\mathrm{mix}(T_0) + |v|^2/2)$, $h_\mathrm{mix}$ the mixture enthalpy
([Energy of a Carrying Drop](energy.md)).

## Gallier's deposition law

Instead of a constant share, the share can follow the closure of Gallier et al.'s lobe-growth model [Gal21]
(pp. 13–14), at the metal's current diameter and the cap's mass fraction:

$$
\dot m_\mathrm{ox} = -\xi(d_\mathrm{Al}, f_\mathrm{ox})\,\nu\,\dot m_\mathrm{Al}, \qquad
\xi = g(d_\mathrm{Al})\,h(f_\mathrm{ox}) \in [0, 1].
$$

- $h$ is their Fig. 11, the deposited fraction against $f_\mathrm{ox}$ at $d_\mathrm{Al}$ = 70 µm: its six computed
  points (0.0695, 0.101, 0.150, 0.193, 0.280, 0.521 at $f_\mathrm{ox}$ = 0, 0.1, 0.3, 0.5, 0.7, 0.9) joined linearly,
  and held at 0.521 past 0.9 (no point beyond, while $f_\mathrm{ox}$ reaches 1 at burnout).
- $g$ is the least-squares line through their Fig. 7 (the deposited fraction of a drop without a lobe against
  $d_\mathrm{Al}$, with thermophoresis and diffusiophoresis, six sizes from 20 to 400 µm), over its value at 70 µm, so
  that the law at 70 µm is Fig. 11: $g = 1 - 2.532\times10^{-3}\,(d_\mathrm{Al}/\mu\mathrm{m} - 70)$, held at its 20 and
  400 µm values (1.127, 0.164) outside them.

Gallier states the product form and the two figures; the normalisation at 70 µm and the three holds (below 20 µm,
above 400 µm, past $f_\mathrm{ox}$ = 0.9) are IGLOO's readings, not the paper's. Gallier's computations hold at 1 atm in
a quiescent gas for 20–400 µm; every burning drop passes below 20 µm at the end of its burn, and the log notes the held
ends.

Along the burn $dm_\mathrm{ox}/dm_\mathrm{Al} = -\nu\,\xi(d_\mathrm{Al0}(m_\mathrm{Al}/m_\mathrm{Al0})^{1/3}, f_\mathrm{ox})$:
a path in the metal's mass that holds no time, so the residue's mass over the injected metal depends only on the law
and the injected size. With Gallier's densities at 2570 K the residue's size ratio $\beta = d_\mathrm{res}/d_\mathrm{Al0}$
is 0.581, 0.565, 0.507, 0.400 at 20, 70, 200, 400 µm, against their 0.57, 0.55, 0.49, 0.40. Since the cap's mass is no
function of the metal's alone, each parcel takes **its own stretch** at injection, on the path from its injected size
and initial oxide,

$$
c = \left(\frac{d_\mathrm{Al0}}{d_{p0}}\right)^n \int_0^1 \frac{ds}{F(f_\mathrm{ox}(s))},
\qquad \frac{dy}{ds} = -\nu\,\xi\!\left(d_\mathrm{Al0}\,s^{1/n}, \frac{y}{s^{3/n} + y}\right)\frac{d\,s^{3/n}}{ds},
\quad y = \frac{m_\mathrm{ox}}{m_\mathrm{Al0}},
$$

so its burn time stays $d_{p0}^n/K_\mathrm{eff}$, as for a constant share (the path by fourth-order Runge–Kutta in $s$,
the integral by the midpoint rule on 4096 cells): $c$ = 1.342, 1.329, 1.203 at 20, 70, 400 µm ($n$ = 1.8, no initial
oxide). The yield, the initial oxide and the residue act as with a constant share.

How the gas books a carrying drop: [Energy of a Carrying Drop](energy.md); what is left at burnout:
[The Burnout Residue](residue.md).

## References

- [Gal21] Gallier, S., Braconnier, A., Godfroy, F., Halter, F., Chauveau, C., "The role of thermophoresis on aluminum
  oxide lobe formation," *Combust. Flame* 228:142–153, 2021.
- [Liu21] Liu, J., Chu, Q., Chen, D., "On Modeling the Combustion of a Single Micron-Sized Aluminum Particle with the
  Effect of Oxide Cap," *ACS Omega* 6(50):34263–34275, 2021.

# Solidification

A freezing material models a molten droplet (alumina leaving a
solid-rocket chamber is the case in view) that cools through its melting point,
**supercools** to a nucleation temperature, freezes abruptly with an adiabatic
**recalescence** back to the melting point, holds a **plateau** there while the rest
of the latent heat leaves by convection (and radiation, for a material with an emissivity),
and then cools as a **solid**.  A solid heated
to the melting point (in gas hotter than it) **melts** there on the same plateau and
continues as a liquid.  Nothing evaporates: a drop's mass changes only by breakup,
which acts on the liquid and keeps the stream mass ([Breakup on the liquid](breakup.md)).

The state holds the position, the velocity, the **temperature** and the **frozen mass fraction** $f \in [0,1]$; a
drop that also breaks up holds its number rate $\dot n_p$ (system 7). The phase (liquid, undercooled liquid, plateau,
solid) is carried beside the state. The input: [Solidification](../../../user/configure/solidification.md).

The enthalpy, the density and the diameter of a freezing drop: [Enthalpy and Size](enthalpy.md). Breakup while
the drop is liquid: [Breakup on the Liquid](breakup.md). How the integration finds each change of phase:
[Event Location](../../numerics/time/events.md).

## Phases and events

With $\dot Q = \pi\, d\, k_g\, \mathrm{Nu}\,(T_g - T_p) + \dot Q_r$ the heat the droplet
receives (the convective heat, see [Heat Transfer](../exchange/heat.md), plus the grey-body exchange
$\dot Q_r = \varepsilon\,\sigma\,\pi\,d^2\,(T_g^4 - T_p^4)$ of a material with an emissivity,
see [Radiation](../exchange/radiation.md), on the plateau as in the two other phases), $c_l$ the
liquid's heat capacity (the material's table), $c_s$ the solid's, $h_\mathrm{fus}$ the heat of fusion, $T_m$ the
melting and $T_n$ the nucleation temperature:

| phase | equations | ends when |
| :--- | :--- | :--- |
| liquid, undercooled liquid | $m\,c_l\,\dfrac{dT_p}{dt} = \dot Q$, $\dfrac{df}{dt} = 0$ | $T_p = T_n$ (nucleation) |
| plateau | $\dfrac{dT_p}{dt} = 0$, $m\,h_\mathrm{fus}\,\dfrac{df}{dt} = -\dot Q$ | $f = 1$ (frozen), or $f = 0$ (molten, in gas hotter than $T_m$) |
| solid | $m\,c_s\,\dfrac{dT_p}{dt} = \dot Q$, $\dfrac{df}{dt} = 0$ | $T_p = T_m$ (melting, in gas hotter than $T_m$) |

**Recalescence.** At nucleation the droplet releases latent heat adiabatically.  With

$$
f_0 = \frac{c_l\,(T_m - T_n)}{h_\mathrm{fus}}
$$

a partly frozen droplet ($f_0 < 1$) returns to $T_m$ with frozen fraction $f_0$ and
enters the plateau.  A droplet undercooled by more than $h_\mathrm{fus}/c_l$
($f_0 \ge 1$) freezes whole during the recalescence and continues as a solid at the
temperature that conserves its enthalpy,

$$
T = T_n + \frac{L(T_n)}{c_s}, \qquad L(T) = h_\mathrm{fus} - (c_l - c_s)(T_m - T),
$$

$L(T)$ being the latent heat at $T$ implied by the two heat capacities; when
$L(T_n) < 0$ the solid lands below $T_n$.  The two branches meet at $f_0 = 1$: there
$c_l\,(T_m - T_n) = h_\mathrm{fus}$, so $L(T_n) = c_s\,(T_m - T_n)$ and both give
$T = T_m$ — the temperature after recalescence is continuous in the undercooling.  At the
end of the plateau the solid starts at $T_m$; a molten droplet continues as a liquid at
$T_m$.

**Melting.** A solid that reaches $T_m$ enters the plateau at $T_m$ with the frozen
fraction that conserves its enthalpy,

$$
f = 1 - \frac{c_s\,(T - T_m)}{h_\mathrm{fus}},
$$

$f = 1$ at the crossing itself and below 1 when the threshold is applied from a state
already past it.  The plateau rate then melts it at $\dot Q(T_m)/(m\,h_\mathrm{fus})$,
the latent heat coming from the gas, until $f = 0$; it continues as a liquid, which
supercools and nucleates again if it meets cooler gas.

**Initial phase.** A droplet injected at or below $T_n$ is solid ($f = 1$), one
between $T_n$ and $T_m$ undercooled, one at or above $T_m$ liquid.

## Alumina

For alumina the NIST-JANAF tables ([JANAF98], Al₂O₃ liquid and α-Al₂O₃) give $T_m = 2327$ K,
$\Delta H_\mathrm{fus} = 111.1$ kJ/mol ($1.09$ MJ/kg), a liquid heat capacity of 192.5 J/(mol K) ($1.89$ kJ/(kg K))
and a solid one of 138.9 J/(mol K) ($1.36$ kJ/(kg K)) at the melting point. The default nucleation temperature,
0.8 $T_m$, is a nominal undercooling; set it from data for the material.

The particle files of a freezing material end every row with the frozen fraction $f$, from which a reader derives
the phase ([Frozen fraction](../../../user/reference/output-files.md#frozen-fraction)).

## V&V

The jump, the plateau rate, the enthalpy continuity at every switch, the three regimes of freezing and of melting
against their closed forms, the event positions, the energy deposited per plateau cell, breakup on the liquid, the
solid density and a varying liquid heat capacity: [Solidification V&V](../../../vv/solidification.md).

## References

- [JANAF98] Chase, M. W., Jr., *NIST-JANAF Thermochemical Tables*, 4th ed., *J. Phys. Chem. Ref. Data*, Monograph 9,
1998.

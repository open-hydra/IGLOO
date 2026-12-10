# Breakup on the Liquid

A solidifying material may also break up ([Breakup](../breakup/index.md)).  Breakup acts while the drop is liquid, in
the liquid and undercooled-liquid phases, and nowhere else: it stops at nucleation, stays
off on the plateau (freezing or melting) and in the solid, and resumes only after a
complete re-melt.  A threshold on the frozen fraction would change nothing below $f_0$:
the recalescence takes the drop from $f = 0$ to $f_0$ in one event ($f_0 = 0.81$ for
alumina at the default undercooling), and a threshold above $f_0$ would break a partly
solid drop with the liquid's surface tension and viscosity.

TAB and ETAB act through events: their material stays in system 6, and the breakup event is applied only on a step
taken in a liquid phase. Pilch–Erdman, Reitz–Diwakar and Reitz KH-RT carry a rate equation for the number rate, and
with solidification they make **system 7**: the state holds $T_p$, $f$ and $\dot n_p$, the droplet mass $m = \dot m/\dot n_p$ from the stream flow $\dot m$ and $d$ from $m$ and
$f$ ([Density and diameter](enthalpy.md#density-and-diameter)):

| phase | $dT_p/dt$ | $df/dt$ | $d\dot n_p/dt$ |
| :--- | :--- | :--- | :--- |
| liquid, undercooled liquid | $\dot Q/(m\,c_l)$ | 0 | the breakup model's rate |
| plateau | 0 | $-\dot Q/(m\,h_\mathrm{fus})$ | 0 |
| solid | $\dot Q/(m\,c_s)$ | 0 | 0 |

The phase changes only at events, so the rate switches off and on at a step boundary,
never inside a step.

**State at the switches.**  At nucleation a TAB or ETAB oscillator is set to rest
($y = \dot y = 0$: a frozen drop keeps no deformation).  The KH-RT shed reference and
RT timer stay frozen with the drop; at a complete re-melt the RT timer restarts from the
re-melt time, so the frozen interval never counts as RT growth time, and the mass
stripped before freezing is carried to the next shed.  A KH child is born in its
parent's phase (a liquid one, $f = 0$), never re-classified from its temperature.

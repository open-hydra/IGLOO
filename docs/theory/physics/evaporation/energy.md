# The Drop's Energy

With a uniform temperature, outside the boiling branch, the energy equation carries the latent sink:

$$
m\,c_{p,p}\,\frac{dT_p}{dt} = \dot Q + \dot m\,L_v + \dot Q_r
$$

(MHB98 eq. 3, with the radiative exchange $\dot Q_r$ added; $\dot m < 0$). $\dot Q$ is the convective heat, replaced by
the model's own for ASM and TC and multiplied by $f_2$ with blowing; $\dot Q_r$ is never multiplied by $f_2$
([Radiation](../exchange/radiation.md)). The vapour leaves at the drop's temperature, so no sensible enthalpy is carried.

With a parabolic profile, and in the boiling branch, the vapour leaves at the surface temperature ($T_s$; $T_B$ when
boiling), and the equation carries the enthalpy of the surface liquid in excess of the mean (Dombrovsky and Sazhin
2003):

$$
m\,\frac{d\bar h}{dt} = \dot Q(T_s) + \dot Q_r(T_s) + \dot m\,\bigl[L_v(T_s) + h_l(T_s) - \bar h\bigr],
$$

at a constant $c$: $m\,c\,d\bar T/dt = \dot Q + \dot Q_r + \dot m\,L_v + \dot m\,c\,(T_s - \bar T)$, with $\dot Q_s$ in
place of $\dot Q$ when boiling. When the drop also breaks up, the carried term, like the latent one, takes the
evaporated rate only: the breakup share stays in the parcel at the mean state. The gas receives the vapour at
$h_l(T_s) + L_v(T_s)$, so drop and gas together conserve energy.

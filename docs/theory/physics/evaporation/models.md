# Evaporation Models

Five gas-side models give the rate of an evaporating drop. Each starts from the surface state of
[Evaporation](index.md#the-surface-state); the interface model may lower its surface fraction first
([Interface and Blowing](interface.md)).

## d²-law

Stagnant-film ($\mathrm{Sh} = \mathrm{Nu} = 2$) quasi-steady evaporation (Godsave 1953; Spalding 1954):

$$
B_T = \frac{c_{p,g}\,(T_g - T_p)}{L_v}, \qquad
\dot{m} = -2\pi\,d\,\frac{k_g}{c_{p,g}}\,\ln(1 + B_T) \quad \text{if } B_T > 0.
$$

This is the canonical $d^2$-law constant $K = 8\,k_g \ln(1+B_T)/(\rho_p\,c_{p,g})$. The model is driven by $B_T$ and
never uses the surface fraction $X_s$, so the interface model has no effect on it.

## CEM — Classical Evaporation Model

Spalding (1954) with the Ranz–Marshall convective Sherwood number:

$$
D_v = \frac{k_g}{\rho_g\,c_{p,g}\,\mathrm{Le}}, \qquad
\mathrm{Sc} = \mathrm{Pr}\,\mathrm{Le}, \qquad
\mathrm{Sh} = 2 + 0.6\,\mathrm{Re}^{1/2}\,\mathrm{Sc}^{1/3},
$$

$$
\dot{m} = -\pi\,d\,\rho_g\,D_v\,\mathrm{Sh}\,\ln(1 + B_M).
$$

## CEM-B — CEM with the 1/3 rule

Hubbard, Denny and Mills (1975): the gas properties are taken at the film temperature $T_f = T_p + (T_g - T_p)/3$.
Density, viscosity and conductivity are scaled from their far-field values by the ideal-gas law and a power law
(exponent 0.7), and the Reynolds number is corrected for the film's density and viscosity:

$$
\dot{m} = -\pi\,d\,\rho_f\,D_{v,f}\,\mathrm{Sh}_f\,\ln(1 + B_M),
$$

every subscript-$f$ quantity at $T_f$.

## ASM — Abramzon–Sirignano

Abramzon and Sirignano (1989): an extended film with the Stefan flow. With the Frössling correlation (coefficient
0.552) and the film correction

$$
F(B) = \frac{(1+B)^{0.7}\,\ln(1+B)}{B},
$$

the modified Sherwood and Nusselt numbers follow from five passes of the $\phi$–$B_T$–$F_T$ loop:

$$
\mathrm{Sh}^* = 2 + \frac{\mathrm{Sh}_0 - 2}{F(B_M)}, \qquad
\phi = \frac{c_{p,v}}{c_{p,g}}\frac{\mathrm{Sh}^*}{\mathrm{Nu}^*\,\mathrm{Le}}, \qquad
B_T = (1 + B_M)^\phi - 1, \qquad
\mathrm{Nu}^* = 2 + \frac{\mathrm{Nu}_0 - 2}{F(B_T)}.
$$

ASM replaces the convective heat by its own. The gas-side heat that reaches the drop (their eq. 24, without the
latent term; $B_T$ by their eqs. 13, 22–23) is

$$
\dot{Q}_\mathrm{evap} = -\dot{m}\,\frac{c_{p,v,\mathrm{eff}}\,(T_g - T_p)}{B_T},
$$

with $c_{p,v,\mathrm{eff}}$ the vapour heat capacity at film conditions. The latent sink is added by the energy
equation, not here.

Near equilibrium the model avoids cancellation: below $B_M = 10^{-2}$, $\ln(1+B_M)$ and
$B_T = e^{\phi\,\ln(1+B_M)} - 1$ come from their series (eight terms, truncation below $10^{-17}$ relative), and so does
the $\ln(1+B)$ of $F(B)$. The rate and $B_T$ keep their relative precision as $B_M \to 0^+$, and the heat tends to the
convective heat without Stefan flow, $\pi\,d\,k_g\,\mathrm{Nu}_0\,(T_g - T_p)$.

## TC — Tonini–Cossali

Tonini and Cossali (2012): an analytical variable-density Stefan–Fuchs model, in the one-equation form of Antonov et
al. (2024, eq. 9). In the molar frame, with $X_\infty$ the far-field vapour mole fraction and
$M_\infty = X_\infty M_v + (1 - X_\infty) M_g$, the non-dimensional rate $\hat m$ solves

$$
\hat m + (\tilde T_s - 1)\,\mathrm{Le}_v\,\bigl[f(\hat m/\mathrm{Le}_v) - 1\bigr] = \frac{M_v}{M_\infty}\ln\frac{1 - X_\infty}{1 - X_s},
\qquad f(x) = \frac{x}{1 - e^{-x}},
$$

with $\tilde T_s = T_p/T_g$ and $\mathrm{Le}_v = k_g/(c_{p,v}\,D_v\,\rho_g)$ the Lewis number on the vapour heat capacity
($c_{p,g}$ when $c_{p,v}$ is not given). The equation is monotone; a safeguarded Newton iteration (a bisection bracket,
tolerance $10^{-13}$, at most 30 steps) from the isothermal exact solution solves it. The mass rate is

$$
\dot{m} = -\pi\,d\,\rho_g\,D_v\,\mathrm{Sh}\,\hat m, \qquad \mathrm{Sh} = 2 + 0.6\,\mathrm{Re}^{1/2}\,\mathrm{Sc}^{1/3},
$$

the Ranz–Marshall factor an engineering extension of the quiescent model ($\mathrm{Sh} = \mathrm{Nu} = 2$). TC replaces
the convective heat by its own blowing-corrected form: with $\chi = -\dot m\,c_{p,v}/(\pi\,d\,k_g\,\mathrm{Nu})$,

$$
\dot{Q}_\mathrm{evap} = -\dot{m}\,\frac{c_{p,v}\,(T_g - T_p)}{e^{\chi} - 1},
$$

which tends to the conduction limit $\pi\,d\,k_g\,\mathrm{Nu}\,(T_g - T_p)$ as $\chi \to 0$. As for ASM, the latent
sink is the energy equation's.

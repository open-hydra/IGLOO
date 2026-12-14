# Beckstead Law

Beckstead's correlation of about 400 aluminium burn-time measurements gives $t_b \propto d^n$ with $n \approx 1.8$
(range 1.5–1.8): below the diffusion-controlled $d^2$ law, which is why an evaporation model must not be reused here.
IGLOO takes the implied regression

$$
d^n(t) = d_0^n - K_\mathrm{eff}\,t
$$

and differentiates it into a mass rate (with $m = \rho_p \pi d^3/6$):

$$
\dot{m} = -\frac{\rho_p\,\pi\,K_\mathrm{eff}}{2\,n}\; d^{\,3-n},
$$

so the burn time $t_b = d_0^n/K_\mathrm{eff}$ is exact by construction. For $n = 1.8$ the rate scales as $d^{1.2}$.

## The effective oxidizer

The rate follows the **effective oxidizer mole fraction** of the gas around the parcel, after Beckstead's ranking of
the oxidizers (O₂ ≈ 2× H₂O ≈ 5× CO₂), the mole fractions $C$ those of the gas sample:

$$
X_\mathrm{eff} = C_{\mathrm{O}_2} + 0.6\,C_{\mathrm{H}_2\mathrm{O}} + 0.22\,C_{\mathrm{CO}_2},
\qquad
K_\mathrm{eff} = K_\mathrm{burn}\; X_\mathrm{eff}.
$$

The effective oxidizer enters linearly, as in Beckstead's final correlation ([Beck05], p. 541:
$t_b X_\mathrm{eff}\,p^{0.1}T_0^{0.2} = 0.00735\,D^{1.8}$); the exponent 0.9 sometimes quoted is Belyaev's earlier
$D^{1.5}$ fit. The correlation's weak dependence on pressure and initial temperature, $p^{0.1}\,T_0^{0.2}$, is not
applied: it is folded into $K_\mathrm{burn}$, given at $X_\mathrm{eff} = 1$ in m$^n$/s.

A coupler that gives IGLOO the species of the gas gives each material the weights of its oxidizers (those above for
aluminium, the reaction's for another fuel); $X_\mathrm{eff}$ is then read at each evaluation, and a parcel in a gas
without oxidizer does not burn. IGLOO alone takes $X_\mathrm{eff} = 1$.

## Ignition gate

Below the ignition temperature $T_\mathrm{ign}$ (2350 K by default, the melting of the alumina shell) the particle is
**inert**: $\dot m = 0$ exactly, and only drag, convective heat and radiation act. A particle at exactly
$T_\mathrm{ign}$ burns.

## Heat release

Burning heats the particle: the sign is opposite to the latent sink of evaporation. The energy equation is

$$
m\,c\,\frac{dT_p}{dt} = \dot Q_c + \dot Q_r + \beta_\mathrm{part}\,q_\mathrm{comb}\,|\dot m|
$$

($m\,dh_p/dt$ on the left when the state is the enthalpy), with $\dot Q_c$ the
convective heat ([Heat Transfer](../exchange/heat.md)), $\dot Q_r$ the radiative exchange ([Radiation](../exchange/radiation.md)) and
$q_\mathrm{comb}$ the heat of combustion per unit mass burnt (about 31 MJ/kg for aluminium).

!!! warning "The heat partition $\beta_\mathrm{part}$"
    $\beta_\mathrm{part}$ is the share of the heat of reaction deposited on the particle rather than in the detached
    flame. The literature constrains it weakly, so it is an explicit input with default 0 (no heat back to the
    particle). In hot-particle regimes the results can depend on $\beta_\mathrm{part}\,q_\mathrm{comb}$: sweep it
    before trusting predicted particle temperatures.

When the drop is consumed: [Burnout](index.md#burnout). A Beckstead drop that keeps part of its product:
[Carried Material](carried.md).

## References

- [Beck05] Beckstead, M. W., "Correlating Aluminum Burning Times," *Combust. Explos. Shock Waves* 41(5):533–546,
  2005.

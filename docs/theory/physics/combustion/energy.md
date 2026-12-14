# Energy of a Carrying Drop

The gas source values a capped parcel at its mixture enthalpy, each material on its own datum,

$$
h_p = \frac{m_\mathrm{Al}\,(c_\mathrm{Al}T + h^\mathrm{off}_\mathrm{Al}) + m_\mathrm{ox}\,(c_\mathrm{ox}T + h^\mathrm{off}_\mathrm{ox})}{m},
$$

so a carrying material needs the **absolute** datum ([The enthalpy datum](../../../user/reference/phase-format.md#the-enthalpy-datum)).
Per kilogram of metal burnt the books then hand the gas $h_\mathrm{Al}(T) - \xi\nu\,h_\mathrm{ox}(T)$: the metal that
burns in the gas leaves at $h_\mathrm{Al}$, the oxygen the cap draws comes from the gas at $h_{\mathrm{O_2}}$, and the
heat of forming the cap's oxide, $\xi\,q_r$ with $q_r = h_\mathrm{Al} + (\nu - 1)h_{\mathrm{O_2}} - \nu\,h_\mathrm{ox}$, is
in the source.

The Beckstead law releases no reaction heat of its own: $\beta_\mathrm{part}\,q_\mathrm{comb}|\dot m|$ heats the particle
and is paid from the gas's books, and the rest of the heat of combustion is the gas's to release when it burns the
vapour. A gas solver that reads the net mass a capped material gives,
$\dot w = -(1 - \xi\nu)\dot m_\mathrm{Al}$, recovers the burn rate $|\dot m_\mathrm{Al}| = \dot w/(1 - \xi\nu)$, burns
$(1 - \xi)|\dot m_\mathrm{Al}|$ of metal vapour, takes $\xi(\nu - 1)|\dot m_\mathrm{Al}|$ of oxygen, and does not release
$\xi\,q_r$ again. The net mass alone cannot tell the rate at $\xi = 1/\nu = 0.5293$, where it is zero; the carried
material deposited on the parcels and the one a consumed parcel gives the gas, reported beside it, tell it at every
$\xi$ and under Gallier's law ([Rows of the mass source](../coupling.md#rows-of-the-mass-source)).

The product's datum in the test cases is anchored on JANAF's liquid alumina at its melting point [JANAF98]:
$h_\mathrm{ox} = 1887.6\,T - 1.723894\times10^{7}$ J/kg, the slope JANAF's constant liquid heat capacity. With a solid
heat capacity of 1360 J/(kg K) and a heat of fusion of $1.08949\times10^{6}$ J/kg the solid branch meets α-alumina at
$T_m$ ([Solidification](../solidification/index.md)).

## References

- [JANAF98] Chase, M. W., Jr., *NIST-JANAF Thermochemical Tables*, 4th ed., *J. Phys. Chem. Ref. Data*, Monograph 9,
  1998.

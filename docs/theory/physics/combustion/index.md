# Combustion

Two burning laws are available:

- **Beckstead**: the $d^n$ law of a burning metal drop, fitted to burn times ([Beckstead Law](beckstead.md));
- **direct**: the $d^2$ law of a drop that vaporises at its burning temperature, its vapour burning in the gas
  ([Direct Law](direct.md)).

Both use the state of an evaporating drop: position, velocity, temperature (or enthalpy) and the drop's mass. A
material does not burn and evaporate at once (evaporation is dropped with a warning), nor burn and break up.

A Beckstead drop may also keep part of what it forms. It then **carries a second material** beside its own
([Carried Material](carried.md)): an aluminium drop and its alumina cap is the
case in view. At burnout the carried material may become a parcel of its own
([The Burnout Residue](residue.md)).

The input: [Combustion](../../../user/configure/combustion.md).

## Burnout

A burning (or evaporating) drop whose mass falls to $m \le m_b = \min(10^{-6} m_0, 10^{-20}\,\mathrm{kg})$, $m_0$ its
reference mass ([When a Parcel Ends](../../numerics/time/end.md)), is **consumed**. The parcel ends inside the
domain, and everything it still carried at the entry of its cell (mass, momentum, energy) goes to the gas there. The
same happens when the integration of a consuming parcel fails. For a drop that carries a material the test is on the
metal's mass; with the residue on, the carried material becomes a parcel instead of going to the gas
([The Burnout Residue](residue.md)).

A burning parcel is removed only while it burns: at or above $T_\mathrm{ign}$ under Beckstead, at or above
$T_\mathrm{burn}\,(1 - 10^{-10})$ under direct ([When a drop burns](direct.md#when-a-drop-burns-and-its-temperature)). A parcel
at the removal mass that does not burn (one injected below the burnout size into a gas that never ignites it) goes on
as an inert parcel. Evaporating drops are removed on their mass alone.

A burnout diameter can replace the built-in mass: the drop is then handed whole to the gas at that diameter.

## V&V

The closed-form $d^n$ regression, the ignition gate, Beckstead's burn times in air, the cap's growth and burn rate
against Gallier's exact lobe, the stretch with and without an initial cap, the deposition law, the residue's birth,
books and freezing, and the direct law on [GG09]'s eqs. 4 and 5: [Combustion V&V](../../../vv/combustion.md).

## References

- [Beck05] Beckstead, M. W., "Correlating Aluminum Burning Times," *Combust. Explos. Shock Waves* 41(5):533–546,
  2005.
- [GG09] Gallier, S., Godfroy, F., "Aluminum Combustion Driven Instabilities in Solid Rocket Motors," *J. Propuls.
  Power* 25(2):509–521, 2009 (eqs. 4 and 5 p. 510, the burning drop's temperature p. 511).
- [Gal21] Gallier, S., Braconnier, A., Godfroy, F., Halter, F., Chauveau, C., "The role of thermophoresis on aluminum
  oxide lobe formation," *Combust. Flame* 228:142–153, 2021.
- [Liu21] Liu, J., Chu, Q., Chen, D., "On Modeling the Combustion of a Single Micron-Sized Aluminum Particle with the
  Effect of Oxide Cap," *ACS Omega* 6(50):34263–34275, 2021.
- [Herm81] Hermsen, R. W., "Aluminum Oxide Particle Size for Solid Rocket Motor Performance Prediction," *J.
  Spacecraft Rockets* 18(6):483–490, 1981.
- [JANAF98] Chase, M. W., Jr., *NIST-JANAF Thermochemical Tables*, 4th ed., *J. Phys. Chem. Ref. Data*, Monograph 9,
  1998.

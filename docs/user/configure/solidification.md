# Solidification

A molten drop that freezes: `solidification = on` in `[IGLOO-Physics]` (`off` by default). Its constants are in
`[IGLOO-Solidification]`, or on the line:

| Constant | Meaning | |
| :--- | :--- | :--- |
| `T-melt` | melting temperature [K] | required |
| `h-fus` | heat of fusion [J/kg] | required |
| `cp-solid` | heat capacity of the solid [J/(kg K)] | required |
| `T-nuc` | nucleation temperature [K], below `T-melt` | not given or 0: 0.8 `T-melt` |
| `rho-solid` | density of the solid [kg/m³] | not given or 0: the liquid's |

ATLAS takes the first three from its thermodynamic database when it has both the liquid and the solid.

The `Cp` and `Density` of `properties.dat` are the liquid's. A solidifying material may break up (while liquid) but
not evaporate or burn; setup stops the run on either. Theory:
[Solidification](../../theory/physics/solidification/index.md).

For alumina the NIST-JANAF tables give $T_m$ = 2327 K, $h_\mathrm{fus}$ = 1.09 MJ/kg, $c_l$ = 1.89 kJ/(kg K) and
$c_s$ = 1.36 kJ/(kg K) at the melting point. The default `T-nuc` is a nominal undercooling: set it from data.

The frozen fraction of each parcel is the column `f` of its particle files
([Frozen fraction](../reference/output-files.md#frozen-fraction)).

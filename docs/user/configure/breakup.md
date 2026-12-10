# Breakup

`breakup` in `[IGLOO-Physics]` picks the model; `[IGLOO-Breakup]` or the line may give its constants, all optional:

| Model | Constants (default) |
| :--- | :--- |
| `Pilch-Erdman` | `Cd` (1.0), `B` (0.116) |
| `Reitz-Diawakar` | `WeBag` (6), `Cb` (π), `Cstrip` (0.5), `Cs` (20) |
| `Reitz-KHRT` | `B0` (0.61), `B1` (20), `Ctau` (1), `CRT` (0.1), `mShedLim` (0.03), `WeLimit` (6) |
| `TAB` | `Comega` (8), `Cmu` (5), `WeCrit` (6), `method` (2; 1 the chi-square law, 2 Rosin–Rammler), `n` (3.5) |
| `ETAB` | `k1` (0.2222), `k2` (0.2222), `WeCrit` (6), `WeTrans` (80), `Comega` (8), `Cmu` (5) |

`WeCrit` is the critical Weber number as written. `Comega`, `Cmu` and `WeCrit` go to the model the material runs, TAB
or ETAB. A constant that the material's model does not read is reported by a warning. The log prints the full set of
each breaking material.

A breaking material needs its surface tension `sigma` and its viscosity `mu-liq`
([Material Constants](constants.md#constants-of-the-properties)). Theory: [Breakup](../../theory/physics/breakup/index.md).

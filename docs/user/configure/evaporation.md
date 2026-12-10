# Evaporation & Boiling

The models are chosen in `[IGLOO-Physics]`. Their constants are in `[IGLOO-Evaporation]` and `[IGLOO-Phase]`, or on
the material's line of the phase file.

## Models

| Key of `[IGLOO-Physics]` | Values (default) | Meaning |
| :--- | :--- | :--- |
| `evaporation` | `none`, `d2-law`, `CEM`, `CEM-B`, `ASM`, `TC` (`none`) | the evaporation model |
| `evaporation-interface` | `VLE`, `LK` (`VLE`) | the surface state: equilibrium, or Langmuir–Knudsen non-equilibrium |
| `liquid-conduction` | `ITC`, `P2T` (`ITC`) | a uniform temperature inside the drop, or a parabolic profile |
| `boiling` | `clamp`, `ZGR` (`clamp`) | above the boiling point: cap the gas-side model, or the Zuo–Gomes–Rutland boiling branch |
| `evaporation-blowing` | `none`, `LK` (`none`) | the Stefan-blowing reduction of the convective heat, the same for every material |

Setup stops the run on `evaporation-interface = LK` with the d²-law (which does not use the surface state), and on
`P2T` or `ZGR` on a material that does not evaporate.

## Constants

| Constant of `[IGLOO-Evaporation]` | Unit | Needed by |
| :--- | :---: | :--- |
| `boiling-temperature` (or `Tboil`) | K | evaporation |
| `boiling-pressure` | Pa | none: the pressure of `boiling-temperature`, 101325 when not given |
| `lewis-number` | – | evaporation |
| `vapour-molar-mass` | kg/kmol | evaporation, or the column `Mv` |
| `vapour-specific-heat` | J/(kg K) | evaporation, or the column `Cpv` |
| `alpha-e`, the accommodation coefficient | – | `evaporation-interface = LK` |

The vapour in the gas around a parcel is the gas's own: a coupler that gives IGLOO the species of the gas (hydra)
gives each evaporating material its vapour, and its parcels stop evaporating where the gas is saturated. IGLOO alone
takes a dry gas. The constant `vapour-mass-fraction` was removed and stops the run; `evaporation = none` switches
evaporation off.

Evaporation also needs `latent-heat`, and `P2T` needs `k-liq` and `mu-liq`
([Material Constants](constants.md#constants-of-the-properties)). Theory: [Evaporation](../../theory/physics/evaporation/index.md).

## Saturation pressure

Without a `Psat` column the saturation pressure follows Clausius–Clapeyron through
(`boiling-temperature`, `boiling-pressure`), using the latent heat and the vapour's molar mass. A boiling point given
at another pressure than one atmosphere is moved once at setup to the boiling point at one atmosphere on the same
line, and the log prints both ([Evaporation](../../theory/physics/evaporation/index.md#saturation-pressure)). Setup stops the run when
the line has no boiling point at one atmosphere.

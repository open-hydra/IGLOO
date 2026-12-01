# Material Constants

A constant of a material comes from `input.ini` or from the material's line of the phase file, which ATLAS writes.
**`input.ini` always wins.**

## Where a constant comes from

| `input.ini` | Line of the phase file | IGLOO takes |
| :--- | :--- | :--- |
| a value | 0 or missing | the value of `input.ini` |
| `-` or missing | a value | the value of the line |
| a value | a value | the value of `input.ini`, **with a warning** that gives both |
| `-` or missing | 0 or missing | nothing: **the run stops** if a model of the material needs it |

In `input.ini` each constant takes **one value per material**; `-` leaves a material to its line (or to the table):

```ini
[IGLOO-Solidification]
T-melt = - 2327       ; the first from the phase file, the second from here
```

!!! warning "0 in the two files"
    In `input.ini` 0 is a value; on the line it means "not given". A constant that must be 0, such as `q-comb` or
    `beta-part`, goes in `input.ini`. For the words, `none` (`carried`) and `off` (`residue`) are the 0.

- A material takes only the constants of the models it runs. The others may be there: ATLAS writes them all.
- The constants have no hidden defaults, except those that the page of each model gives ([The constants of each model](#the-constants-of-each-model)).
- The log lists each constant given, with the file it comes from.
- A key that is no constant of its section, or a value that is not one finite number in its range, stops the run.

## Constants of the properties

These are in `[IGLOO-Phase]`; the vapour's and the boiling point's are in `[IGLOO-Evaporation]`
([Evaporation & Boiling](evaporation.md#constants)). A material that takes a property from its column has `-`.

| Constant | Unit | Needed by | Or the column |
| :--- | :---: | :--- | :--- |
| `latent-heat` | J/kg | evaporation; `combustion = direct` | `Lv` |
| `k-liq` | W/(m K) | `liquid-conduction = P2T` | `Conductivity` |
| `mu-liq` | Pa s | breakup; `liquid-conduction = P2T` | `Viscosity` |
| `sigma` | N/m | breakup: surface tension | `Sigma` |
| `emissivity` | – | none: without it, no radiation; above 1 it is cut to 1 with a warning | `Emissivity` |

## A constant beside its column

| Quantity | Constant in `input.ini` | Constant on the line |
| :--- | :--- | :--- |
| `k-liq`, `mu-liq`, `sigma`, `emissivity`, `vapour-specific-heat` | it replaces the column, with a warning | the run stops |
| `latent-heat`, `vapour-molar-mass` | the run stops: `Psat` goes with their columns | the run stops |

## The constants of each model

| Section | Page |
|---|---|
| `[IGLOO-Evaporation]` | [Evaporation & Boiling](evaporation.md#constants) |
| `[IGLOO-Combustion]` | [Combustion](combustion.md) |
| `[IGLOO-Solidification]` | [Solidification](solidification.md) |
| `[IGLOO-Breakup]` | [Breakup](breakup.md) |

# Physical Models

A material needs its **models** and the **constants** they read:

```mermaid
flowchart LR
    M["[IGLOO-Physics]<br/>the models: one word for all<br/>the materials, or one each"]
    C["[IGLOO-Phase], [IGLOO-Combustion], ...<br/>the constants: one value per material"]
    L["phase.txt<br/>one line per material:<br/>its constants"]
    P(("a material"))
    M --> P
    C -- "wins" --> P
    L --> P
```

- **The models** are chosen in `[IGLOO-Physics]` of `input.ini`, and nowhere else.
- **The constants** come from `input.ini` or from the material's line of the phase file, which ATLAS writes
  ([Where a constant comes from](constants.md#where-a-constant-comes-from)).
- **The tabulated properties** are in the property table. Some constants may also be a column of it
  ([Constants of the properties](constants.md#constants-of-the-properties)).

At setup IGLOO prints the models of each material, and each constant with the file it comes from.

| Model | Switch it on | Its constants | Theory |
|---|---|---|---|
| [Drag](drag-heat.md) | `drag = <name>` | | [Drag](../../theory/physics/exchange/drag.md) |
| [Convective heat](drag-heat.md) | `heat-transfer = <name>` | | [Heat Transfer](../../theory/physics/exchange/heat.md) |
| [Radiation](drag-heat.md#radiation) | `emissivity` > 0 | `[IGLOO-Phase]` | [Heat Transfer](../../theory/physics/exchange/heat.md) |
| [Evaporation](evaporation.md) | `evaporation = <model>` | `[IGLOO-Phase]`, `[IGLOO-Evaporation]` | [Evaporation](../../theory/physics/evaporation/index.md) |
| [Conduction inside the drop](evaporation.md) | `liquid-conduction = P2T` | `[IGLOO-Phase]` | [Evaporation](../../theory/physics/evaporation/index.md) |
| [Boiling](evaporation.md) | `boiling = ZGR` | | [Evaporation](../../theory/physics/evaporation/index.md) |
| [Solidification](solidification.md) | `solidification = on` | `[IGLOO-Solidification]` | [Solidification](../../theory/physics/solidification/index.md) |
| [Combustion](combustion.md) | `combustion = direct` or `Beckstead` | `[IGLOO-Phase]`, `[IGLOO-Combustion]` | [Combustion](../../theory/physics/combustion/index.md) |
| [A carried material](combustion.md#a-carried-material) | `carry = constant` or `Gallier21` | `[IGLOO-Combustion]` | [Carried Material](../../theory/physics/combustion/carried.md) |
| [Breakup](breakup.md) | `breakup = <model>` | `[IGLOO-Phase]`, `[IGLOO-Breakup]` | [Breakup](../../theory/physics/breakup/index.md) |
| [Wall erosion](erosion.md) | an `[IGLOO-Erosion]` section | `[IGLOO-Erosion]` | [Wall Erosion](../../theory/physics/erosion.md) |

## Models of each material

The keys of `[IGLOO-Physics]` take **one word for all the materials, or one per material**, in the order of the
phase file. `drag`, `heat-transfer`, `evaporation-blowing` and `body-accel` are the same for every material:

```ini
[IGLOO-Physics]
drag           = Schiller-Naumann
heat-transfer  = Ranz-Marshall
combustion     = Beckstead none      ; the first material burns
carry          = constant none       ; and carries the second,
solidification = off on              ; which freezes
```

- A material's word holds for all its groups. Words beyond the materials are ignored, with a warning; too few stop the
  run.
- One word for all the materials does not make a material with **0 groups** burn or carry. A word of its own does.
- To give the groups of one substance different models, write it as several materials with different names.

## Models that exclude each other

On one material:

| | Evaporation | Combustion | Breakup | Solidification |
|---|---|---|---|---|
| **Evaporation** | | evaporation is dropped, with a warning | yes | the run stops |
| **Combustion** | evaporation is dropped, with a warning | | the run stops | the run stops |
| **Breakup** | yes | the run stops | | yes, while liquid |
| **Solidification** | the run stops | the run stops | yes, while liquid | |

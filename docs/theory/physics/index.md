# Physics

IGLOO follows drops and particles through a steady gas. Each computational particle is a **parcel**: it stands for
$\dot n_p$ real drops per second, all alike. A parcel carries its position, velocity and temperature and, when they
change, its mass and its number rate. These are integrated in time from the inlet to the domain exit, through the
gas the parcel meets.

Drag and heat exchange act on every parcel. Evaporation, breakup, burning or freezing act when its material asks
for them. Each combination is one system of ordinary differential equations.

## The eight systems

| System | Material | What changes besides position, velocity, temperature |
| :--- | :--- | :--- |
| 1. inert | no phase change, no continuous breakup | nothing |
| 2. evaporating | evaporates | the drop's mass |
| 3. breaking | breaks up at a continuous rate | the number rate |
| 4. evaporating and breaking | both | the drop's mass and the number rate |
| 5. burning | burns (Beckstead or direct) | the drop's mass |
| 6. freezing | solidifies | the frozen fraction |
| 7. freezing and breaking | solidifies, and breaks up while liquid | the frozen fraction and the number rate |
| 8. burning and carrying | burns and keeps part of its product | the metal's mass and the carried mass |

The numbers are only labels: the V&V pages use them. The equations of each system are in
[The Parcel](governing-equations/index.md). Breakup by events (TAB, ETAB) adds no equation: it changes the
parcel between two steps, so a material that breaks this way stays in system 1, 2 or 6.

The input that selects each model: [Physical Models](../../user/configure/models.md).

## Pages

| Topic | What it covers | Pages |
|---|---|---|
| Governing equations | the parcel's state, its motion, the equations of each system, the property tables | [The Parcel](governing-equations/index.md), [The Equations of Each System](governing-equations/systems.md), [Property Tables](governing-equations/properties.md) |
| Exchange with the gas | the drag force and the convective heat, their correlations, radiation | [Exchange with the Gas](exchange/index.md), [Drag](exchange/drag.md), [Heat Transfer](exchange/heat.md), [Radiation](exchange/radiation.md) |
| Evaporation | the surface state, the models, the interface and blowing, conduction inside the drop, boiling, the drop's energy | [Evaporation](evaporation/index.md), [Models](evaporation/models.md), [Interface and Blowing](evaporation/interface.md), [Conduction Inside the Drop](evaporation/internal-conduction.md), [Boiling](evaporation/boiling.md), [The Drop's Energy](evaporation/energy.md) |
| Solidification | undercooling, recalescence, the plateau, melting, the enthalpy and the size of a freezing drop | [Solidification](solidification/index.md), [Enthalpy and Size](solidification/enthalpy.md), [Breakup on the Liquid](solidification/breakup.md) |
| Combustion | Beckstead's law, the direct law, a drop that carries what it forms, its energy, the burnout residue | [Combustion](combustion/index.md), [Beckstead Law](combustion/beckstead.md), [Direct Law](combustion/direct.md), [Carried Material](combustion/carried.md), [Energy of a Carrying Drop](combustion/energy.md), [The Burnout Residue](combustion/residue.md) |
| Breakup | the continuous-rate and the event-based models, new parcels | [Breakup](breakup/index.md), [Continuous-Rate Models](breakup/continuous.md), [Event-Based Models](breakup/events.md) |
| Wall erosion | the impact, Oka et al. and Neilson–Gilchrist | [Wall Erosion](erosion.md) |
| Coupling with the gas | the mass, momentum and energy the parcels give the gas | [What the Gas Receives](coupling.md) |

```mermaid
flowchart LR
    gas(("Gas"))
    parcel(("Parcel"))
    residue(("Residue"))
    gas -- "drag, heat, radiation" --> parcel
    parcel -- "mass, momentum, energy" --> gas
    parcel -- "breakup: child parcels" --> parcel
    parcel -- "burnout: carried material" --> residue
```

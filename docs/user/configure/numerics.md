# Numerics

The keys are in `[IGLOO-Numerics]`. Those of the integrator and of the reflections have their own pages:

| For | Page |
|---|---|
| `ode-solver`, the tolerances and the limits of the integration | [Integrator & Tolerances](../advanced/integrator.md) |
| `graze-standoff`, `corner-clear`, `max-reflections` | [Grazing Reflections](../advanced/reflections.md) |
| `mdot-max` | [Parcel Injection](injection.md#on-the-inlet-faces) |

## The gas at a parcel

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `gas-order` | `2` | how the gas is sampled at a parcel: `1` the value of the cell's centre, `2` a second-order reconstruction ([Gas-state interpolation](../../theory/governing-equations.md#gas-state-interpolation)) |

With `gas-order = 2` the gas near a boundary also depends on the code of the face
([The gas ghost ring](../reference/connected-faces.md#the-gas-ghost-ring)).

## Smoothing the fields

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `mollify` | `on` | smooth the source and Eulerian fields before writing them ([Field Mollification](../../theory/mollification.md)) |
| `mollify-passes` | `8` | the number of smoothing passes; the filter width is about $\sqrt{n/2}$ cells. `0` turns smoothing off |

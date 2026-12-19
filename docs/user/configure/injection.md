# Parcel Injection

Each parcel stands for a stream of equal drops. IGLOO places the parcels once, at setup, on the inlet faces or at the
points you give. The keys are in `[IGLOO-BC]`.

```mermaid
flowchart TD
    q{"x, y or z<br/>in [IGLOO-BC]?"}
    faces["On the inlet faces of bc.txt<br/>spacing: ds, fsample, mdot-max"]
    points["At the given points<br/>mdot and diam are required"]
    q -- no --> faces
    q -- yes --> points
```

## On the inlet faces

By default IGLOO places the parcels on the inlet faces of `bc.txt`:

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `ds` | `0` | the spacing of the parcels on the inlet [cm]. `0`: one parcel at the centre of each inlet cell. Above 0: a hexagonal packing at that spacing, with every inlet cell the packing misses given one parcel ([Placing the Parcels](../../theory/numerics/injection/index.md)). Column 9 of `bc.txt` overrides it cell by cell |
| `ds-degen` | `0` | skip inlet cells smaller than this [cm] (collapsed cells at edges); 0 is off |
| `fsample` | `1` | with one parcel per cell, use only every `fsample`-th inlet cell |

`[IGLOO-Numerics] mdot-max` caps the mass flow of one parcel, so that a heavily loaded cell gets more parcels. It is in
[g/s], and 0 (the default) switches it off.

The mass flow, velocity, temperature and size of each parcel come from its inlet cell
([Inlets](../boundaries/inlets.md)).

## At given points

Giving any of `x`, `y`, `z` places the parcels at those points instead, and ignores the inlets:

| Key | Meaning |
| :--- | :--- |
| `x`, `y`, `z` | the injection points [m], one value or a list |
| `mdot` | the mass flow of each parcel [kg/s] |
| `diam` | the diameter of each parcel [m] |
| `temp0` | the initial temperature [K]; default: the gas temperature at the parcel's point |
| `up`, `vp`, `wp` | the initial velocity [m/s]; a component not given is 0; none of the three given: the gas velocity at the parcel's point |

`mdot` and `diam` are required. One value stands for every point. The gas at the parcel's point is its cell's value
at gas order 1 and, at gas order 2, the gas interpolated at the point, as the integration samples it.

How the parcels fill an inlet: [Placing the Parcels](../../theory/numerics/injection/index.md).

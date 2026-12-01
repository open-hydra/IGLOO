# Grazing Reflections

A parcel that a body force or the gas presses onto a symmetry face (300) reflects again and again. Three keys of
`[IGLOO-Numerics]` control it. They are read again at every sweep ([Runtime Changes](../configure/runtime-changes.md)):

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `graze-standoff` | `0.01` | after a grazing impact on a symmetry face, the distance the parcel is set back from it, in parcel diameters ([below](#grazing-and-steep-impacts)); 0 or less is ignored with a notice |
| `corner-clear` | `on` | after a reflection, set the parcel clear of every symmetry face of its cell, not only the one it hit |
| `max-reflections` | `10000` | a parcel is dropped after this many reflections at boundary faces; below 1 keeps the value in force |

## Grazing and steep impacts

An impact whose normal speed is below 2 % of the speed is grazing: the parcel is set back
`graze-standoff` diameters along the face normal, at least $10^{-9}$ m and at most 1 % of the cell's size along it.
This is the height a parcel pressed onto the plane falls back from. A smaller value resolves the contact more finely
at more reflections per second, about as the inverse square root: an 11.89 µm parcel bouncing along 0.146 m of plane
under gravity reflects 9 100 times at the default (the `sym-plane-bounce` case). A steeper impact is mirrored and
restarts $10^{-12}$ m inside.

A grazing impact keeps the tangential velocity and sets the normal one to zero (the parcel slides), which prevents
micro-bounce skating at nearly parallel trajectories. The set-back is a contact length: the height the parcel falls back
from before it touches the plane again.

## Corners

In the corner of two symmetry planes, `corner-clear = on` moves the parcel along the face it hit until it is clear
of the other one too: until it stands the set-back off every symmetry face of its cell. With `off`, the set-back along
one normal can leave the parcel beyond the other face.

## Where the impact is taken

The impact itself is taken on the step that crossed the face: the cubic through the step's two end states (positions and velocities at its start and end), at its first crossing of the face plane. Position, velocity and time are those of that point: the velocity there points out of the domain, so its image points back in, and the time after the reflection lies within the step, however short the hops (a parcel pressed onto the plane by a body force rebounds in hops shorter than the solver's steps, a step then holding a whole hop). A specular rebound restarts 1e-12 m inside along the normal, a grazing one at the grazing set-back. A step without usable data (no duration, a chord parallel to the face, no outward crossing on the cubic) takes the crossing on its straight chord. Verified by `test_hop_crossing` and the `sym-plane-hop` case.

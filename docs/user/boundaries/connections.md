# Connections & Chimera

ATLAS finds the partner of every connected face cell and writes it in `bc.txt`. Nothing is set in IGLOO: setup checks
each pair, and a particle that crosses goes on in the block it enters.

| Code | Name | What happens to the particle |
|---|---|---|
| `101` | Conformal connection | Conformal block interface: the particle continues in the partner block (see [Block Connections](../reference/connected-faces.md#block-connections-101)). An extra data line follows with the partner block/i/j(/k)/face and the four orientation integers. |
| `201` | Periodic transport | Translational periodicity: position is shifted by the vector from the exit face center to the partner face center; velocity is unchanged. The partner cell is read from the extra data line. |
| `102` | Chimera (overset) face | The block overlaps another one: the particle continues in whichever block contains it (see [Chimera faces](../reference/connected-faces.md#chimera-faces-102)); one found in no block leaves the domain there. The record carries the donor cells of the two ghost layers behind the facelet. |
| `105`, `106` | Cut-overlap face | An owner block cuts another one: 105 is a facelet of the owner on the cut, 106 a facelet of the cut block inside the owner; the records carry a 102's donor payload and the cut itself is in `INPUT/<prefix>cut.txt` (see [Cut-overlap faces](../reference/connected-faces.md#cut-overlap-faces-105-106)). Read and checked; the parcels are tracked by ownership at `gas-order = 1` (a point of the cut block that the owner covers is the owner's); at `gas-order = 2` the setup stops with `IGLOO: gas-order 2 on a cut-overlap mesh is not supported by this version`. |
| `100` | Unresolved connection | ATLAS's code for a connection or chimera facelet that found no partner or donor; header only. The particle leaves the domain there. |

## Block connections (`101`) { #block-connections-101 }

Conformal connections join coincident faces of two blocks. The containment tests include the faces, so the interface
leaves no gap. The source and the Eulerian fields beside it are smoothed as across an interior face when both faces are
normal to the same index direction; otherwise the setup warns and smooths with zero flux.

A connection whose partner does not name it back stops the run. Every check:
[Block connections](../reference/connected-faces.md#block-connections-101).

## Periodic faces (`201`) { #periodic-faces-201 }

Periodic faces (`bcdef` 201) shift the particle:

$$p \;\leftarrow\; p + (\text{partner face center} - \text{exit face center})$$

Velocity is unchanged. After the shift the integration continues from the partner cell in the partner block, and the trajectory in a new zone: without `print-dcell` the wrap writes two rows at one time, the state before the transport and after it, the second opening the zone; with `print-dcell` set the wrap is a cell crossing, and the first row written after it opens the zone (see [Trajectories](../reference/output-files.md#trajectories)). This mirrors the MOSE translational-periodic convention; rotational periodicity is not implemented.

A periodic face whose partner face is not periodic stops the run
([Periodic faces](../reference/connected-faces.md#periodic-faces-201)).

## Chimera faces (`102`) { #chimera-faces-102 }

A chimera face lies inside another block. Three things to know:

- **Particles** are looked for in the donor cells first, then in every block. One that no block contains leaves the
  domain there (a *rim exit*).
- **Deposits** made in an overlap appear in every block that covers the place, as in the gas solver. A plain sum over
  the blocks counts them twice: subtract the mirrored totals the log prints.
- **Donors** must be complete. Read the line `[IGLOO] chimera facelets: ...` of the log: it counts the facelets with an
  empty donor layer and those ATLAS left unresolved (`100`).

How the overlap is shared: [Chimera faces](../reference/connected-faces.md#chimera-faces-102).

## Check the connections

At the end of a sweep the log counts the block changes and the rim exits:

```
 [IGLOO] block changes: N via the connected cell, M via the block sweep, K rim exits; ...
```

With complete records on a conformal or overlapping interface M is 0
([The particle search](../reference/connected-faces.md#the-particle-search)).

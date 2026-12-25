# block-partner-refuse (`mpi-partner-refuse`)

`set_partner_face` (`src/lib/obj_IGLOO.f90`) takes the partner gas of one face of an owned block, one layer at a
time; it refuses an argument outside its range. Deck: a 2-block box at gas order 2 (`tools/make_box_case.py --blocks
2`, `standard/drag-stokes`'s `input.ini` with `gas-order = 2`), map `0,1`, 2 ranks × 1 thread. `blocksweep
--bad-partner KIND` sets up, flushes `set-up done` on every rank behind a barrier, then calls `set_partner_face` on
its first rank face with one argument out of range and the others valid:

| leg | argument | refused with |
|---|---|---|
| P-block | a block beyond the mesh | `the block is not in the mesh` |
| P-owner | a block another rank owns (face 1) | `a block another rank owns` |
| P-face | face 7 | `face 1-6, layer 1 or 2` |
| P-layer | layer 3 | `face 1-6, layer 1 or 2` |
| P-extent | arrays one cell longer than the face | `the arrays are not the face's cell range` |

`check.py`: per leg the rank witness, both ranks' `set-up done`, a non-zero exit, the message, and no rank printing
that the call returned. The extent check reads the temperature array's shape; the other arrays are taken at that
shape.

RED: the owner and the extent checks removed: P-owner, P-extent (the call returns on both ranks); the layer bound
raised to 3: P-layer; the block's and the face-layer messages changed: P-block, P-face and P-layer (a removed range
check would index outside the mesh before the check line).

# block-partner-refuse (`mpi-partner-refuse`)

What the partner layers of gas order 2 refuse in block mode (`set_partner_face`, `checkPartnerSet` and the coverage
check of the set-up, `src/lib/obj_IGLOO.f90`). Every run at 1 thread, within 120 s.

**The arguments of `set_partner_face`.** Deck: a 2-block box at gas order 2 (`tools/make_box_case.py --blocks 2`,
`standard/drag-stokes`'s `input.ini` with `gas-order = 2`), map `0,1`, 2 ranks. `blocksweep --bad-partner KIND` sets
up, flushes `set-up done` on every rank behind a barrier, then calls `set_partner_face` on its first rank face with
one argument out of range and every other argument valid (each input passes every other check):

| leg | argument | refused with |
|---|---|---|
| P-block | a block beyond the mesh | `the block is not in the mesh` |
| P-owner | a block another rank owns (face 1) | `a block another rank owns` |
| P-face | face 7 | `face 1-6, layer 1 or 2` |
| P-layer | layer 3 | `face 1-6, layer 1 or 2` |
| P-species | density with one species more than the gas | `density does not hold the gas's species count` |
| P-vcomp | velocity with 4 components | `velocity does not hold 3 components` |
| P-density, P-velocity, P-temperature, P-mil, P-kl, P-gam, P-R | that array one cell longer than the face along m | `<array> is not the face's cell range` |
| P-density-n … P-R-n | the same, one cell longer along n | `<array> is not the face's cell range` |

Per leg the rank witness, both ranks' `set-up done`, a non-zero exit, the message, and no rank printing that the call
returned.

**The partner check.** `blocksweep --gas INPUT/solfile.tec --partner-check` on the same deck:

| leg | run | expected |
|---|---|---|
| C-none | no layer handed (`--no-partner`) | `... was never handed (set_partner_face)` in the output, non-zero exit |
| C-reset | the layers handed and checked, then `reset_state(gas)` and the check again with no layer handed (`--reset-again`) | the first check passes on both ranks, the second stops with the same message; no rank returns from it |

A gas import at `reset_state` zeroes the blocks another rank owns, the partner layers with them, so the host hands
the layers again after every reset.

**The coverage of the set-up.** Deck `block_run.split_face_deck`: block 1 (4 × 8 × 4 cells of 0.01 m) has two
blocks behind its face 2, block 2 (rows 1–3) and block 3 (rows 4–8), which meet each other at y = 0.03 m.

| leg | map | expected |
|---|---|---|
| S-split | `0,1,2` at 3 ranks | one verdict on every rank: the rank whose block reads the cell names it, then every rank stops inside set-up (`ABORT: … beyond the two layers at the shared face` at least once; MPI_ABORT may end a rank before it prints); no rank's set-up done |
| S-one | `0,1,1` at 2 ranks (both blocks behind the face on one rank) | set up on both ranks, exit 0 |

A rank holds the two layers of a partner block only behind its own shared face; on the split face a ghost node of
block 2 or 3 next to y = 0.03 m reads a cell of block 1 behind the other block's part of the face, which no rank hands
across ranks. The rank that finds such a node names the block, the ghost node and the block it reads; the verdict is
reduced over the ranks, and every rank stops with one message.

RED (each a scratch build of its own): each check of `set_partner_face` removed in turn (the call returns on both
ranks, or reads outside an array); the layer bound raised to 3: P-layer; the block's and the face-layer messages
changed: P-block, P-face and P-layer (a removed range check would index outside the mesh before the check line); the
body of `checkPartnerSet` emptied: C-none and C-reset; the flags kept at the gas import: C-reset (the second check
passes); the coverage check removed: S-split; the n half of a shape check removed: its -n leg (the m leg passes);
the verdict's reduction over the ranks removed: S-split (the ranks that find nothing end their set-up).

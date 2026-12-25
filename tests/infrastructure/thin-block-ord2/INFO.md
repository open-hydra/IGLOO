# thin-block-ord2

At gas order 2 the ghost ring of a block is first filled by linear extrapolation from each face, ghost = 2 c(1) −
c(2), with c(1) the cell at the face and c(2) the next one inward (`fillGhostGradient`, `src/lib/obj_block.f90`). In a
block one cell thick along a direction, the index of c(2) is the ghost ring across the block. The fill takes the
block's one cell there instead (2 c − c = c, exact in floating point: no gradient across one cell).

Deck: `tools/make_box_case.py --nx 2 --blocks 2` (two blocks, each one cell thick along x, joined by a 101 face),
`standard/drag-stokes`'s `input.ini` with `gas-order = 2`. The solver runs twice at 1 thread with its heap filled with
165 and with 85 at each allocation (`MALLOC_PERTURB_`).

`check.py`: T1 both runs exit 0, write the source field and an exit record with rows; T2 every file of `OUTPUT/`
byte for byte equal between the two runs.

RED: the fill reading c(2) as before: T2, four of the five files differ (the exit record, scatter, trajectories,
source field), measured at fill 165 against an unfilled heap.

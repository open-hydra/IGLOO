# block-ghost-junction (`mpi-ghost-junction`)

At gas order 2 a block's ghost ring takes, at a connected face, the gas of the connected block interpolated at each
ghost node, from that block's own ring as the linear fill leaves it. In block mode the connected block may be another
rank's: that rank computes the node's value and sends it to the rank that owns the ring's block (`fillGhostRing`,
`src/lib/obj_IGLOO.f90`), so no rank reads the gas of a block it does not own. This case holds the ring of every
owned block against the one-rank ring where one face meets the blocks of several ranks and where three or four
blocks meet, every run at 1 thread within 120 s.

Decks (`tools/block_run.lattice_deck`: blocks on one lattice of 0.01 m cells, conformal at every joint, a gas that
differs in every cell; `standard/drag-stokes`'s `input.ini` with `gas-order = 2`):

| deck | blocks |
|---|---|
| `tee` | block 1 (4 × 8 × 4 cells) has blocks 2 (rows 1–3) and 3 (rows 4–8) behind its face 2; 2 and 3 meet at y = 0.03 m |
| `tee-curved` | the same, every node's x moved by 0.3 h sin(0.6 J + 0.4 K) and y by 0.3 h sin(0.7 I) (I, J, K its lattice indices): the joints are curved |
| `corner` | four blocks of 4 × 4 × 3 cells around one edge along z, curved as `tee-curved` |
| `layer` | the tee one cell thick (planar), a wall (301) on y = 0 and a symmetry plane (300) on y = 0.08 m, the two faces beside the junction |
| `layer-curved` | the same, curved as `tee-curved` with x independent of z |

`blocksweep --gas INPUT/solfile.tec --ring-check` at 1 rank, and under each map, each run plain and with `--poison`
(the gas of every block another rank owns, interior and ring, set to 1e30 before the fill; finite, so a zero weight
leaves no trace):

| deck | maps (ranks) |
|---|---|
| `tee` | `0,1,2` (3), `0,1,1` (2), `0,0,1` (2), `0,1,2` at 4 ranks (rank 3 owns no block) |
| `tee-curved` | `0,1,2` (3), `0,1,1` (2) |
| `corner` | `0,1,2,3` (4), `0,1,1,0` (2), `0,1,2,3` at 5 ranks |
| `layer` | `0,1,2` (3), `0,1,1` (2), `0,1,2` at 4 ranks |
| `layer-curved` | `0,1,2` (3), `0,0,1` (2) |

| id | gate | expected |
|---|---|---|
| R1 | every run | exit 0 within 120 s; a multi-rank run reports its ranks |
| R2 | each rank's ring file (every owned block's ring entries as hex words) | the blocks it owns; each entry the 1-rank entry, word for word |
| R3 | every ring word | below 1e29 in magnitude (no poison) |
| R4 | per rank, the ghost links of its blocks whose source another rank owns (`n l2 rg`) | n > 0 summed over the ranks; on a curved deck's one-block-per-rank map some links read the source's second layer (l2: a node two layers deep or more, or a ring node beyond the shared face, which the linear fill takes from layers 1 and 2) and some a node of the source's ring (rg); on the one-layer decks, whose links reach no second layer, rg alone: their ring reads lie at the wall and beyond the open faces, none at the symmetry side, where a ghost node mirrors its own block (no link); the symmetry side enters R2 through the corner node mirrored from a face ghost another rank sent |

A rank that owns no block fills no ring and sends and receives nothing, and it still enters each exchange: the legs
with one rank more than blocks end like the others.

RED (each a scratch build of its own): the receiver computing the value from its own copy of the source block (its
gas zero, or 1e30 poisoned): R2 on every multi-rank leg, R3 on the poisoned ones; the first link of a message left
out (the counts kept): R2; the first two links of each message swapped: R2; a rank with no link to send or receive
skipping the exchange: the legs with an idle rank end at the 120 s limit (R1), the others pass; the links of one
block differing on the ranks other than 0: every multi-rank leg stops in set-up, `the ghost links of block 1 differ
between the ranks` (no driver option gives the ranks different meshes; the plant drops a link).

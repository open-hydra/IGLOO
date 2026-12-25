# block-partner-gas (`mpi-partner-gas`)

At gas order 2 the ghost ring of a block at a 101 or 201 face is interpolated from the partner block's cells. In
block mode the partner block may be another rank's, whose gas this rank does not import: the parent hands two layers
of the partner's cells behind each shared face (`set_partner_face`, layer 1 the cells at the face, layer 2 the next
ones inward) and `fillGhostPartners` fills the ring from them. Decks, at `gas-order = 2`:

| deck | built from |
|---|---|
| `ord2-dual` | `infrastructure/two-fam-bc-2blk-ord2-dual` (two blocks of unequal cells joined by a 101 face, a gas temperature gradient along x) |
| `periodic-x` | `tools/make_box_case.py --blocks 2 --no-inlet --periodic-x --gradient 1000` (a 101 face and a 201 pair between the two blocks) |
| `wavy` | the same with `--wave-x 0.3`: every node's x moved by 0.3 dx sin(0.6 j), j its row along y, so every face x = const is curved alike |

`blocksweep --gas INPUT/solfile.tec --partner-check` runs at 1 rank and, with `--owner 0,1`, at 2 ranks × 1 thread.
At 2 ranks the gas of the block a rank does not own is set to 1e30 (finite: 0 × 1e30 = 0 leaves no trace where a NaN
would), the layers are handed from the driver's copy of the gas file and checked (`checkPartnerSet`), then the ghost
gradients and the partners are filled; each rank writes its owned blocks' ring entries (every index outside 1 … N) as
hex words.

`check.py`: G1 both runs exit 0, the 2-rank run prints `MPI ranks = 2`; G2 rank r's ring of its block equals the
1-rank ring of that block entry by entry; G3 no word of the ring is 1e29 or more in magnitude; G4 the 2-rank run again
with layer 2 handed as 1e30 (`--poison-layer2`): the ring entries that change are the ones that read layer 2, counted
on every deck and required above zero on `wavy`.

When layer 2 is read. A face ghost node sits at a partner layer-1 cell centre and reads that cell with weight 1. The
ghost nodes along the edges of a face and at its corners are extrapolated along the face; on a flat face they still
land on layer-1 centres, on a curved face they leave them and read layer 2 (and the partner's own ghost ring, built
from layers 1 and 2) with a small weight. So the box decks read layer 1 only (G4 counts 0 there), the curved deck reads
layer 2 at its edge and corner ghosts.

RED: a face cell left out of `set_partner_face`'s loop: G2 and G3 on both blocks; layer 2 never handed: G1, the run
stops `... layer 2 was never handed (set_partner_face)`; layer 2 handed one cell off (the cell beyond it) and layer 2
handed as 1e30 by the hand-over itself: G2 (and G3 for 1e30) on `wavy`, while the box decks stay equal.

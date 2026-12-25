# block-partner-gas (`mpi-partner-gas`)

At gas order 2 the ghost ring of a block at a 101 face reads two layers of the partner block's cells. In block mode
the partner block may be another rank's, whose gas this rank does not import: the parent hands the two layers through
`set_partner_face` and `fillGhostPartners` fills the ring from them. Decks, at `gas-order = 2`:
`infrastructure/two-fam-bc-2blk-ord2-dual`'s (two blocks of unequal cells joined by a 101 face, a gas temperature
gradient along x) and a 2-block box periodic in x (`tools/make_box_case.py --blocks 2 --no-inlet --periodic-x
--gradient 1000`: a 101 face and a 201 pair between the two blocks).
`blocksweep --gas INPUT/solfile.tec --partner-check` runs at 1 rank and, with `--owner 0,1`, at 2 ranks × 1 thread.
At 2 ranks the gas of the block a rank does not own is set to 1e30 (finite: 0 × 1e30 = 0 leaves no trace where a
NaN would), the layers are handed from the driver's copy of the gas file, then the ghost gradients and the partners
are filled; each rank writes its owned blocks' ring entries (every index outside 1 … N) as hex words.

The driver checks the handed layers (`checkPartnerSet`, as the step and the sweep do) before the fill.

`check.py`: G1 both runs exit 0, the 2-rank run prints `MPI ranks = 2`; G2 rank r's ring of its block equals the
1-rank ring of that block entry by entry; G3 no word of the ring is 1e29 or more in magnitude. A face cell not handed
leaves the poison in the partner cell the ring reads (G2, G3); a layer never handed stops the run (G1). On both decks
the ghost nodes of the 101 and 201 faces sit at the partner's layer-1 cell centres, so each ghost link reads one
layer-1 cell with weight 1: layer 2's values are not read (handed as 1e30 everywhere, the rings stay bit for bit).

RED: a face cell left out of `set_partner_face`'s loop: G2 and G3 on both blocks; layer 2 never handed: G1, the run
stops `the partner gas of block 1 face 2 layer 2 was never handed (set_partner_face)`.

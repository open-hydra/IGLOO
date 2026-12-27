# block-partner-gas (`mpi-partner-gas`)

At gas order 2 the ghost ring of a block at a 101 or 201 face is interpolated from the partner block's gas. In
block mode the partner block may be another rank's, whose gas this rank does not import: the rank that owns the
partner block computes the ghost nodes' values and sends them (`fillGhostRing`). Decks, at `gas-order = 2`:

| deck | built from |
|---|---|
| `ord2-dual` | `infrastructure/two-fam-bc-2blk-ord2-dual` (two blocks of unequal cells joined by a 101 face, a gas temperature gradient along x) |
| `periodic-x` | `tools/make_box_case.py --blocks 2 --no-inlet --periodic-x --gradient 1000` (a 101 face and a 201 pair between the two blocks) |
| `wavy` | the same with `--wave-x 0.3`: every node's x moved by 0.3 dx sin(0.6 j), j its row along y, so every face x = const is curved alike |

`blocksweep --gas INPUT/solfile.tec --ring-check` runs at 1 rank and, with `--owner 0,1 --poison`, at 2 ranks × 1
thread: at 2 ranks the gas of the block a rank does not own is set to 1e30 (finite: 0 × 1e30 = 0 leaves no trace
where a NaN would), then the ghost rings are filled; each rank writes its owned blocks' ring entries (every index
outside 1 … N) as hex words.

`check.py`: G1 both runs exit 0, the 2-rank run prints `MPI ranks = 2`; G2 rank r's ring of its block equals the
1-rank ring of that block entry by entry; G3 no word of the ring is 1e29 or more in magnitude.

The decks where one face meets several blocks, or three or four blocks meet, are `block-ghost-junction`'s.

RED: the receiver computing the value from its own copy of the partner block: G2 and G3.

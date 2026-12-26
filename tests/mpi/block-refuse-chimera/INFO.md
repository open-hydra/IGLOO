# block-refuse-chimera (`mpi-block-refuse-chimera`)

Block mode hands no parcel across a chimera (102) overlap: a 102 face cell whose donor block another rank owns stops
the run at set-up (`refuseCrossRank`, `src/lib/obj_IGLOO.f90`). Deck: `infrastructure/chimera-2blk-mollify`'s (two
overlapping blocks joined by 102 faces), `blocksweep --owner 0,1 --setup-only` at 2 ranks × 1 thread.

`check.py`: R1 the rank witness and a non-zero exit; R2 the stop's text `chimera across ranks is not supported` and
no particle file written; R3 the same deck under the map `0,0` (both blocks on rank 0, rank 1 owns none) sets up on
both ranks and exits 0: the refusal is of an overlap across ranks, not of every chimera face.

The 103 arm of the refusal is not reachable from a boundary file: the reader reads a connection payload for 101 and
201 only, so a 103 cell keeps `connection(1) = 0` and is a wall, which the refusal skips.

RED: the refusal's message changed: R2; the refusal made to fire on every 102 face whatever the owners: R3.

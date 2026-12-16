# step-offer-gas

The offer (`next_step`) stops on a gas it cannot rate instead of leaving the cell out of the bound: the first
parcel's cell of deck A (`../step-deck-a`, cell (1, 10, 3, 3)) is given a NaN temperature, a temperature of -1 K or a
NaN conductivity (`stepdrive gas nan-t|neg-t|nan-k`), and `next_step(1)` must stop with `IGLOO: time-accurate offer:
parcel <n> sees a gas that is not finite or not above 0 K in cell 1 10 3 3` (the run's failure stop, exit 1). The
cell holds more than one parcel and the parcels are rated in a parallel loop that keeps the first failure recorded:
`<n>` is whichever of them a thread rated first.

RED: the offer without the check: it returns (the NaN conductivity's heat rate dropped from the bound, the NaN and
negative temperatures not read by the Stokes laws), exit 0.

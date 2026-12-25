# block-handover (`mpi-handover`)

The packet exchange of block mode (`src/lib/coupling/IGLOO_Mod_Handover.f90`), deck-free:
`tests/support/blocksweep.f90 --handover-selftest` at 3 and at 4 ranks × 1 thread. Rank r sends rank
mod(r + k, P) a FULL packet of parcel 100 r + k (k = 0 … P−1) and rank mod(r + 1, P) three more, of the IDs 1,
0x7FF0000000000001 and 0x7FF8000000000001 (as doubles, a signalling and a quiet NaN pattern). Each rank rebuilds
the packets it expects, in source-rank order, and compares them word for word with what it received; rank 0 also
broadcasts the three IDs' bits as doubles, which every rank must receive bit for bit. A second round on the same
outbox: every rank but the last sends rank d a packet of parcel 1000 + 10 r + d with r + d + 1 state words (packets
of unequal lengths), the last rank sends nothing; each rank must receive its P − 1 packets bit for bit (an outbox the
first round left full, a count or displacement from one length, a silent rank's empty buffer: each fails here).

`check.py`: H1 each run exits 0 and prints the driver's `MPI ranks = P`; H2 each of the P ranks prints its
`[PASS]` line, with P − 1 packets in round 2 (a rank that finds a packet out of place, short or overwritten prints
`[FAIL]` and aborts the run).

RED: the receive displacements left at 0 (`rdsp = 0` in `exchange_packets`): H1 and H2 at 3 and 4 ranks, every rank
prints `[FAIL]`; the outbox not emptied by the exchange (`outbox_clear` skipped at its end): round 2 fails.

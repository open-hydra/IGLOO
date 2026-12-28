# ta-rank-inj

Time-accurate injection in block mode, against the closed forms of its ballistic box and against the one-rank run.

Deck: `tools/make_box_case.py --nx 8 --ny 2 --nz 2 --kv 1 --kt 1 --blocks 4 --inlet-last --families 2 --law 2.5
RosinRammler`, every inlet record rewritten by (block, face, m, n, family) (`inj_tools.rewrite_inlets_bf`): block 1
face 1 cells (1,1), (1,2) and block 4 face 2 cells (2,1), (2,2) are 402 (family 1: gp 0.5 kg/s/m², |v| 10, 5, 10,
4 m/s; family 2: gp 0.25, |v| 8, 6, 7, 5; along the inward normal, 600 K), the other inlet cells 400; `phase.txt` `A 2`;
`inj_tools.INI` (NoDrag, NoHeat, binary particle files), `parcels-per-cell = 3`; the gas at 10 m/s along +x;
`stepdrive --bookabs run 3 1e-4 400`, 1 thread. Maps: one rank; 2 ranks `1,0,0,1` (both site blocks on rank 1, rank 0
holds no site); 4 ranks `3,0,1,2` (the gathered site columns arrive from rank 2 first).

The oracle, per step: the release test on the state at its start (pending mass > 0, the site's own parcels in its cell
≤ N, clock − last ≥ τ_res/(N + 1) (1 − 1e-12), τ_res = (dx − ε)/|v|), the whole pending mass released, pending +=
gp A dt; each parcel at its release velocity; IDs base + s + 4 k.

| leg (test) | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| `train` (`mpi-ta-rank-inj`) | T1 each release: count, clock, site point, ID, M, d_p by its ID's stream, velocity; T2 the exits' IDs and M; T3 released + pending = the sites' inflow; T4 the population file: version 4, bases, lastIDs, the in-flight IDs | the oracle | 1e-12 (d_p 1e-13, velocity 1e-11) |
| `train` | S1 `injection-A.bin`; S2 `outloc-A.bin`, `popout-end.bin` (`rank_compare.py --pop`); S3 the `INJ` lines; S4 the books; S5 the hand-over count ≥ the oracle's rank-face crossings; S6 the exit file in the documented order: in block mode by step, group, ID and equal to the 1-rank file reordered so, the 1-rank file by step and group (within a group by slot) | the 1-rank run | bytes; exact; text; the summation bound |
| `restart` (`mpi-ta-rank-inj-restart`) | R1 200 steps on 2 ranks, 200 more on 4 from that file: the records and `INJ` lines of steps 201–400 | the 1-rank run | exact |
| `restart` | R2 the 1-rank file continued on 2 ranks with a site cell turned 400: the stop, a non-zero exit; R3 one rank given a missing file, then a cut one: every rank refuses, rank 0's reason names the other rank, its ID bases at lastID | | text |
| `stop` (`mpi-ta-rank-inj-stop`) | a file whose group-1 lastID and base sit at 2⁶³ − 2, continued on 2 ranks: rank 1's ABORT line with the 64-bit limit, a non-zero exit within 300 s | | text |
| `face` (`mpi-ta-rank-inj-face`) | `--nx 4` (one cell per block along x), every site at 400 m/s, 20 steps at 1 and 2 ranks: each release passes a rank face in its first step (400 m/s × 1e-4 s > 37.5 mm); `injection-A.bin` byte for byte, `rank_compare.py --pop` on the exit records and the population; the hand-overs at stages and step ends at least the releases | the 1-rank run | exact |

Measured, `face`: 152 releases, the 2-rank run's files those of the 1-rank run, 864 hand-overs (576 at stages, 288 at
step ends). S6, `train`: 201 exit records in 107 steps; at 4 ranks 54 steps hold records of two ranks' blocks (0 at 2
ranks: both end blocks are rank 1's); the 1-rank file has 10 rows whose ID is below the one before them in their step
and group (a release takes a freed slot); the 2- and 4-rank files by step, group, ID, equal to it reordered.

RED (each alone): the release evaluated on every rank, not the site's owner: the offer stops on the first parcel another
rank's block holds, `time-accurate offer: parcel 1 rated on rank 0 in block 1 of rank 1` (`train`, 2 ranks; at 4: `on
rank 2 in block 1 of rank 3`); the step's release shards not merged: the release file holds its header only (`train`);
the gathered site columns read in site order, not rank order: the 4-rank `train`; the birth record dropped from the
hand-over packet: `S2`'s birth words; the sites read on rank 0 only: `restart`'s 4-rank continuation stops, `the
population file popout-half.bin holds bytes past its injection sites`; the stop without the abort of every rank: no
ABORT line or a time-out (`stop`); a rank returning before the collective verdict, or the bases not reset on the ranks
that read whole: `restart`'s R3; the merge's sort by group and ID dropped: `train`'s S6, 10 rows out of order at 2
ranks, 22 at 4, and the 4-rank release file differs (S1).

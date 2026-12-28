# steady-rank-101

The steady sweep in block mode (an owner map, one rank per block group) against the one-rank sweep of the same mesh,
with a frozen gas, at 1 thread. A parcel that enters another rank's block stops at the end of its cell update, before
any gas of that block is read, and goes to that rank with the loop's locals at the end of the sweep; that rank runs the
rest of the stopped iteration with the block's gas and goes on: a parcel passes one rank face per sweep. So the sweep
after the K-th, K the most hand-overs of one trajectory, is the one-rank sweep. The arrivals survive a change of the
gas: after one, the sources are the one-rank ones from the (K + 1)-th sweep on the new gas; while the gas changes
before every sweep, the part of a path beyond its j-th rank face starts from a state the previous j sweeps computed,
each on its own gas, and its exit and snapshot rows arrive j sweeps late. The run is `tools/steady_rank.py`'s: its
docstring gives the rules.

Deck: `tools/make_box_case.py --blocks 2` (a 0.15 × 0.05 × 0.05 m box, 60 × 5 × 5 cells, uniform gas at 10 m/s along
+x), two blocks joined by a 101 face at x = 0.075 m, map 0,1; `standard/drag-stokes`'s `input.ini` (Stokes drag, 25
parcels of 11.89 µm from the inlet on block 1's face 1) with every particle stream on: a plane at x = 0.1 m,
`[IGLOO-Parameters] time-end = 0.014` s (every parcel stops at x = 0.128 m: a snapshot of every parcel; x(t) =
10 t − 9 τ (1 − e^(−t/τ)), τ = 1.29 ms), `mollify = off`. `-ord2`: gas order 2, the partner layers handed by the driver.
The 4-block twin (`--blocks 4`, rank faces at x = 0.0375, 0.075, 0.1125 m) runs at 1 rank and at 4 (map 0,1,2,3).
`blocksweep --gas INPUT/solfile.tec --deposits --sweeps 5`. Every parcel crosses each rank face once: K = 1, K = 3 on
the twin.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv | sweeps K + 1 to 5: the exit, scatter, snapshot, plane and injection files | the 1-rank sweep | byte for byte |
| conv | the text trajectories, the segments of a parcel joined (`tools/rank_compare.py`) | the 1-rank sweep | every value exact |
| conv | the deposits' dump (`tools/deposit_check.py`) | the 1-rank sweep | counts exact; each cell's sum within `2 γ(n − 1) A / (1 − γ(n − 1))` |
| conv | the source field `source<tag>.tec`, per cell | the 1-rank sweep | the cell's sum bound (gas order 2: over its 8 octants), plus half a unit of the printed digit |
| K | each parcel's hand-overs from its 1-rank path and the owner map; their largest | the deck's K | equal |
| K | each sweep s ≤ K, per parcel of h hand-overs: its trajectory; its exit and snapshot rows | the 1-rank path if h < s, else its rows before the one that opens segment s; the 1-rank rows when h < s, none else | exact |
| K | sweep K | the 1-rank sweep | at least one file differs |
| G | the twin at 4 ranks, the gas U × 1.02 and × 1.01 on sweeps 1 and 2 (`--gas-ramp 2 0.01`), the file's gas after, 7 sweeps | the 1-rank sweeps on the file's gas | sweeps 6 = M + K + 1 and 7 by the conv rules; sweep 5 differs |
| witness | the last hand-over line: `h = c`, no stage or event count, `c ≥ S`, `S > 0`; c the paths' count: over the sweeps s and the parcels p, max(0, min(h_p, s) − j_p) (h_p the parcel's hand-overs, j_p its parent's before its birth: each sweep moves every unfinished path one face); its most of one parcel (the largest hand-over count any rank packed since set-up) | the segments of the trajectory zones; the 1-rank paths; K | exact |
| shared | every n-rank leg: root's line `[IGLOO] block mode: particle-file items sharing a parcel key: n`, one per sweep | — | n = 0 from sweep K + 1 |
| D | (gas order 1) rows by distance (`print-ds = 0.002` in place of `print-dcell`; the cadence the continuation's last-row position, time and state carry): the 2-block legs in text and with `particle-format = binary`, sweeps 2-5; the hand-over rule not applied (it needs a row per cell crossing) | the 1-rank sweep | as conv; binary byte for byte |
| E | (gas order 1) the Eulerian moments switched between sweeps (`blocksweep --euler-at 3 on|off`: a parcel's state grows or shrinks by the moments): `out-file = S` switched on from sweep 3, `out-file = E+S` switched off, the 2-block legs with binary particle files against the 1-rank legs with the same switches; at `relative-tol = absolute-tol = 1e3` (every step the largest, which the moments cannot move) from sweep 3 on, at the deck's 1e-11 (the moments in the error norm move the steps: the arrivals of sweep 3 lag one sweep, as after a change of the gas) from sweep 3 + K on and sweep 3's source values finite; the euler field `euler1<tag>.tec` per cell and every variable where it exists and no lag runs (from the first compared sweep on, on; sweep K + 1 = 2, off); the hand-over line, root's switch line, which sweeps write an euler field | the 1-rank sweep; 25 parcels x 5 sweeps = 125 hand-overs | particle files byte for byte, the source field as conv; the euler field by `steady_rank.compare_eul`: the numerators within 2 γ(2N + 10) A / (1 − γ(2N + 10)) (N the sweep's Eulerian deposits, A the cell's \|d\| sum, both from the 1-rank tally), each leg's division by the density, half a unit of each printed digit; counts exact |
| O | (gas order 1) an offer to absorb and a removal posted by one rank only: `blocksweep --offer 2`, block 2's owner offers material A 1e-8 kg/s in its cells with i + j + k even and asks 1e-9 kg/s in the others, the other ranks post nothing; 5 sweeps at 1 rank, at 2 ranks (map 0,1: one block per rank) and at 3 ranks (map 0,1: a rank with no block), time limit 180 s; root's OFFERSUM lines (per sweep and block: absorbed, removed and held mass) | an offer acts through the mass held in the sweep before, which in block 2 lags by the hand-over: from sweep 2 on, block 1's sums the 1-rank sweep s's, block 2's and the particle files the 1-rank sweep s − 1's (block 1 has no offer: its rows repeat); sweep 1 holds nothing in block 2 | every leg ends; sums bit for bit (the same parcel states summed in the same order at one thread), particle files as conv; at 1 rank nothing absorbed or removed in sweep 1, both in sweeps 2 to 5, block 2's sums of sweeps 2 and 3 differ |
| R, A (`-ord2`) | O's legs at gas order 2 with one kind posted by block 2's owner: removals only (`--offer-kind remove`, R), then offers only (`--offer-kind offer`, A) | as O: the rank that posted nothing tracks the parcels by geometry cell as the posting rank does (the flag of that kind agreed over the ranks), so block 1's rows and held mass are the 1-rank ones | as O; at 1 rank only removed (R) or only absorbed (A) mass from sweep 2 on |
| F | (gas order 1) an offer and a removal in another rank's block: `blocksweep --foreign-offer`, each rank posts material A in cell (1,1,1) of the first block another rank owns (a valid material, cell and mass: no earlier refusal applies), 1 sweep at 2 ranks (map 0,1) and at 3 ranks (map 0,1: rank 2 owns none) | `add_birth_rate`'s rule | every rank prints both refusals `block b belongs to rank r` and nothing posted (no offer or removal array, the flag false); the run ends |
| P (`-ord2`) | 2 ranks without the partner layers (`--no-partner`) | — | the solve stops: `was never handed (set_partner_face)` |

The continuation also carries the reflection counters (nRefl, nReflTot, nReflW and their checkpoint) and the stall
counter (nStall and the last position): no deck makes them non-zero across a rank face, they are not gated.

Measured: every leg's six particle files from sweep K + 1 on equal the 1-rank sweep's, every source cell printed alike;
sweep K differs in 5 of the 6 files (the 4-rank leg: sweeps 1-3); the 2-rank witness hands 125 parcels over the 5 sweeps
(S = 100), the 4-rank 300 (S = 225), the paths' counts; 0 shared keys in every sweep; D: 6 binary particle files per
sweep, 0 differ (sweeps 2-5); E: 125 hand-overs on each of its four legs; at the loose tolerance sweeps 3-5 0 of 6
binary files differ and 0 source cells printed differently, both directions; at the deck's sweep 3 5 of 6 files differ,
its 7500 source values finite, sweeps 4-5 equal; the euler field compared in 3 sweeps (on, loose), 2 (on, deck), 1
(off, each tolerance): 1500 cells × 6 variables each, 0 printed differently (N = 1300 deposits, 2 γ(2N + 10) / (1 −
γ(2N + 10)) = 5.795e-13), a nonzero density in 750 of rank 0's 750 cells and 550 of rank 1's, 200 cells without
one. The transverse velocities v and w are 0 in every cell of this channel on both legs. The witness's most of one
parcel: 1 at 2 ranks, 3 at 4.

RED (each a build of its own): the scatter phase not restored on the receiver: the scatter file differs; the receiver
starting a new iteration instead of the rest of the stopped one, or the stop placed after the iteration's tail (the tail
run on the stopping rank): the trajectories differ; the segment not advanced: the trajectories differ in sweeps 2-5, 50
items share a key in each of sweeps 2-5, S = 0; rows by distance with the last-row position not restored: D, the
trajectories differ in text and binary in sweeps 2-5. The gas sample of the last right-hand side not restored passes
here: no row of this deck reads it (`steady-rank-db-ord2`'s binary leg sees it). On the library before the steady sweep
in block mode: every multi-rank leg stops (`solve is not available yet`). The state resized without its contents (the
library before the change): E red on every leg, 146 to 148 hand-overs, sweep 3's binary files and 1100 source cells at
1e3, 10 and 4 source values not finite in sweep 3 at 1e-11, sweep 4 too; the physical slots not kept: 150 hand-overs,
sweeps 3 and 4. The new slots 1e30 in place of zero pass: the next cell entry zeroes them before any read. E, each
red on its own lines in every compared sweep of the four legs (the largest |diff|/bound per variable): no Eulerian
deposit from a continued parcel: 750 deposits against 1300, 2200 cells × variables beyond the bound (ρ 1.73e12, u
8.63e11, T 8.63e11, n 1.73e12); the deposit of the piece cut at the face made twice: 1325 deposits, 50 beyond, the
cells before the face (ρ 1.73e12, n 1.73e12; u and T unchanged: both numerators of each cell's only piece double);
the arrivals' moments not summed over ranks: the counts equal (summed apart), 2200 beyond (ρ 1.73e12, u 8.63e11, T
8.63e11, n 1.73e12). The most of one parcel taken on each rank, without the sum over ranks: the twin at 4 ranks
prints 1 against K = 3 (root hands its parcels at their first face); the 2-block deck, where root's most is K, passes.

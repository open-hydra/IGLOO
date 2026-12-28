# steady-rank-residue

Steady block mode with burnout residues continued across a rank face.

Deck: `combustion/burn-box-residue` (25 aluminium parcels in a uniform 10 m/s box; at burnout, x = 72.247 mm, each
leaves a residue of its alumina cap, born undercooled: it freezes, then relaxes) on `tools/make_box_case.py --blocks 2
--kv 1.0 --kt 1.0 --rp 15e-6`, the rank face placed by `--stretch R` (the 4-block twin unstretched: faces at 37.5, 75
and 112.5 mm); 5 sweeps, K = 1, K = 3 on the twin.

The check runs in parts, each its own ctest entry with its own 1-rank legs (`check.py ... --part <part>`):
`mpi-steady-rank-residue-r1` (R = 1.0: conv, K, witness and B), `-after` (F), `-before` (P), `-inside` (N). A 1-rank
leg runs 2 sweeps on its fixed gas: its sweep 2 must be its sweep 1 byte for byte (every particle and field file, the
deposits dump but its SWEEP line, root's scatter quantum lines), and stands for the later sweeps.

The residue's model reads its diameter, mass and heat capacity from the auxiliary array integrate packs at the
parcel's first entry; the parcel's own diameter is recomputed after every segment and can differ from that value in
the last bit. The rank that continues a residue takes the stopping rank's array. Of the models that hold a frozen
diameter (constant mass and one density), only the solidifying one reads it while its own diameter is recomputed:
the residue's; a breakup parcel's is read by none, and a drag-and-heat parcel's diameter is not recomputed.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`), at R = 1.0 | the 1-rank sweep | as there |
| B | R = 1.0: the legs again with `particle-format = binary`; from sweep K + 1 on every binary particle file | the 1-rank file | byte for byte |
| F | the face after the burnout point, R = 1.02, 1.04, 1.06 (74.3, 73.5, 72.8 mm): the 2-block legs in text and binary, from sweep 2 on | the 1-rank sweep | as conv; binary byte for byte |
| P | the face before it, R = 1.08, 1.1 (72.1, 71.4 mm): the parents cross it and burn out on rank 1; the same legs, without the hand-over rule (a parent's last row lies on the face, its burnout past it writes none) | the 1-rank sweep | as F |
| N | the face inside a parent's last solver step before burnout, R = 1.0762280196660314 and 1.0762258643068745 (72.24640 and 72.24648 mm; at R = 1.0 the step runs from 72.24633 to 72.24652 mm): the parent ends on the face, its residue is born in the cell past it, rank 1's block, and rank 0 hands it over before its first step; the same legs (no hand-over rule, no segment zone) the residue zones of sweep 1 and the hand-over line | the 1-rank sweep; rank 0's file: none, the 1-rank file: 25; 25 residues x 5 sweeps = 125 hand-overs | as F; counts exact |

Measured: K = 1 at 2 ranks (50 paths, hand-overs 0 and 1 per parcel), K = 3 at 4 ranks; 125 and 300 hand-overs (N: 125,
the newborns', asserted); every binary leg 8 binary particle files per sweep, 0 differ (sweeps 2-5, the 4-rank twin
4-5); N: 0 residue zones in rank 0's sweep 1, 25 at 1 rank. The hand-over line's most of one parcel: 1 at 2 ranks
(every leg), 3 at 4 ranks: on the twin a parent is handed once (x = 37.5 mm) before its burnout at 72.247 mm, its
residue starts from that count and crosses the faces at 75 and 112.5 mm (hand-overs per path 1 and 3). Each of the
18 1-rank legs: sweep 2 equals sweep 1 in 11 of 11 files.

RED: the auxiliary array not carried (the receiver packs it again): `-r1` (R = 1.0) and `-after` (R = 1.04, 1.06; 1.02
and `-before` pass), the OX outloc, scatter and trajectory files differ in sweeps 2-5, text and binary, and block 2's
source cells; on the library before the carry the same at R = 1.0, 1.04, 1.06 (2, 2 and 6 of 25 residues differ in
text). The newborn's hand-over removed: `-inside`, N stops on every leg at 2 ranks, `IGLOO: block mode: a parcel would
start in a block of another rank`; with that stop removed too (the library before both): N's residues are integrated
by rank 0 in rank 1's block, the OX files and block 2's source differ (cell (1, 1, 1), variable 6: 4.5E-13 against
4.82). The stop removed alone: N passes (the hand-over covers the newborn). A residue's count started from zero
instead of its parent's: `-r1`, the twin's most of one parcel 2 against K = 3. The residues left in their group by
`reset_state` (the next sweep integrates them again): `-r1` and `-after`, every 1-rank leg's sweep 2 differs from its
sweep 1 (6 of 11 files, the OX injection, exit and scatter files and the source field among them), text and binary.

# steady-rank-births

Steady block mode with births (`add_birth_rate`) in every block over two birth passes: a birth starts on its block's
rank and its ID follows the order of the births, pass after pass, whatever the rank count.

Deck: `tools/make_box_case.py --blocks 2` (the twin `--blocks 4`), the materials of `infrastructure/zero-group-line`
(A injected from block 1's inlet, B a line with no injection group), `coupling/exchange-births`'s input.ini with
`mollify = off`, a plane at x = 0.1 m, `time-end = 0.014` s; `blocksweep --births 2`: two passes, each a birth_pass
then one birth of B in the middle cell of every block its rank owns. K = 1; K = 3 on the twin.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`): from sweep K + 1 on every particle file and the source field the 1-rank sweep's; sweeps up to K by the hand-over rule; the hand-over line | the 1-rank sweep | as there |
| N | at 1 rank the birth of pass p in block b has ID (p - 1) nb + b | the rule | exact |
| W | the 2- and 4-rank legs print ` [IGLOO] block mode: births drained per pass (B): 0 <nb> <nb>`; no 1-rank leg | — | present / absent |
| O | births of block 1 only, 2 ranks (60 s: a rank that skips the IDs' collective waits for ever): sweep 2 | the 1-rank sweep | byte for byte |
| Ra | the twin at 2 ranks, map 0,1,0,1, without the second birth_pass: 'births of block 1 after block 3 in one pass' | — | refused |
| Rb | the same at 4 ranks (one block a rank): not refused, the births' IDs differ from the 1-rank IDs | — | as stated |
| Rc | `--births 1 --births-extra-pass` at 2 ranks: 'birth_pass was called 2 times on rank 0 and 1 on rank 1' | — | the run stops |
| I | the ID columns' width over the ranks: the twin at 1 rank and at 2 (map 0,1,1,1), `--births 1 --birth-base 9999998`, `plane-x = 0.025 0.1`, `time-end = 2e-3` s, text and binary, sweeps 1-3: rank 0's birth has ID 9 999 999, rank 1's 10 000 000 to 10 000 002, so B's files take the wide ID columns (the largest ID over every rank above 9 999 999); B's trajectory, exit and plane files | the 1-rank file; the wide columns | the files as conv; text: one row length, the 1-rank file's, every row split on blanks into its header's columns, both ranks' IDs present; binary: ID descriptors `I20` |

Measured: N {1: [1, 3], 2: [2, 4]} and {1: [1, 5], 2: [2, 6], 3: [3, 7], 4: [4, 8]}; W `0 2 2` and `0 4 4`; O 0 of 12
files differ; Rb IDs {1: [1, 2], 2: [3, 4], 3: [5, 6], 4: [7, 8]}; Rc exit 1, the message on both ranks; 81 and 178
hand-overs. I: 0 of B's 3 files differ in each sweep, text and binary; rows of 136, 214 and 130 characters (exit,
plane, trajectory files) at 1 and 2 ranks, IDs 9 999 999 to 10 000 002 in the exit and trajectory files; descriptors
`I20` (the plane file's ID and parent both).

RED: a birth started on rank 0 whatever its block: K sweep 1, exit rows of the born material B; the IDs' collective
skipped by a rank without births: `O: no end in 60 s: a rank skipped the births' collective`. The width chosen from
the rank's own births: I, at 2 ranks rows of 124 and 136 characters in the exit file (194 and 214 in the plane file,
118 and 130 in the trajectory file) against the 1-rank file's 136 (214, 130), each sweep; in binary the 2-rank run
stops, `rank-file merge: shards disagree on a header line`. The births left out of the largest ID: I, the narrow
columns at 1 and 2 ranks, the exit and trajectory rows not split into their header's columns, binary
descriptors `I8` (`I10` in the plane file) against `I20`.

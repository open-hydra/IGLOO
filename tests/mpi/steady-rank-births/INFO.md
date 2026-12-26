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

Measured: N {1: [1, 3], 2: [2, 4]} and {1: [1, 5], 2: [2, 6], 3: [3, 7], 4: [4, 8]}; W `0 2 2` and `0 4 4`; O 0 of 12
files differ; Rb IDs {1: [1, 2], 2: [3, 4], 3: [5, 6], 4: [7, 8]}; Rc exit 1, the message on both ranks; 81 and 178
hand-overs.

RED: a birth started on rank 0 whatever its block: K sweep 1, exit rows of the born material B; the IDs' collective
skipped by a rank without births: `O: no end in 60 s: a rank skipped the births' collective`.

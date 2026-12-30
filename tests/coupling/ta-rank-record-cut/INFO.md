# ta-rank-record-cut

`step-record-cut`'s identity in block mode: an owner map on 2 ranks (`stepdrive --owner 0,1`), where the root
writes the merged records, checks and cuts them, and every rank takes its verdicts and stops alike. Deck D2:
`tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1 --blocks 2` (two blocks joined by 101 at x = 0.075, the
four sites in block 1), NoDrag, NoHeat, 3 stages, dt = 1.37e-3 s, one thread per rank.

| id | gate | oracle |
| :--- | :--- | :--- |
| B | text and binary: `run 3 dt 40` in one go against `out 3 dt 28 20 none 0 0 0` continued by `run 3 dt 20 ... OUTPUT/popout.bin`, all at 2 ranks | `outloc-A`, `injection-A` byte for byte; the root's two notices, each with the one-go binary file's rows of steps 21-28 (by their time); every run's rank witness; the exits of steps 21-28 in block 2 (rank 1) |
| S | text: a directory at `outloc-A.part.dat` and a previous `outloc-A.dat`; a 2-step run saved at step 2; the directory removed, the run continued | one warning a step, the previous file kept, the save's exit length −1; the continuation's `outloc-A.dat` = B's one-go file, one notice of the file replaced |
| M | two materials, binary (`tools/block_run.box_deck --blocks 2`, a 301 wall at x = 0.15, `coupling/step-wall`'s `input.ini`, `erosion/wall-flux`'s materials A and B; `step-record-cut` M's parcels in block 2 and one of A in block 1): `run 1 1e-5 40` against `out 1 1e-5 35 25 none 0 0 0` continued by `run 1 1e-5 15` | both exit records the one-go run's; one notice, `outloc-A.bin`, 1 row; `outloc-B.bin`'s modification time and inode unchanged |
| W | M's carried run with `outloc-A.bin` (to cut) read-only | a non-zero exit, every stop line one text `IGLOO: OUTPUT/outloc-A.bin cannot be written (status N): ...`; both exit records with their bytes, modification times and inodes unchanged (skipped as root) |
| R | M's carried run with `outloc-B.bin` cut 10 bytes short of its length at the save | a non-zero exit, every stop line one text naming `outloc-B.bin`; `outloc-A.bin` (to cut) with its bytes, modification time and inode unchanged |

RED: IGLOO 2.5.0 (B, M: the rows after the save twice; R: no stop); a verdict taken by one rank only (R: the other
rank runs on, or stops otherwise); a refusal checked while the records are changed (R: outloc-A.bin cut).

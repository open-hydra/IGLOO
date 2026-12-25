# step-atomic

A time-accurate run's whole files when one cannot be written, and with `atomic-output = false`; the status of
`write_population`, a coupler's call.

Deck: step-snapshot's (`erosion/wall-flux`'s `INPUT`, materials A in two groups and B in one, its 15 parcels, three
more of A that leave at the second step and two of A at rest, `pop.txt`, `NoDrag`, `NoHeat`). `stepdrive out` runs 10
steps of `1e-4` s with 1 stage, an output after the 5th (tag `-1`) and at the end (untagged): each output writes the source grid file (`source<tag>.tec`), the snapshots
(`snapshot-<mat><tag>.dat`, under a temporary name) and the population (`popout<tag>.bin`, `write_population`
without a status, in place); `end.bin` after the last; the exit records (`outloc-<mat>.dat`) are appended at every
step, in place. Each leg in `OUTPUT/<leg>/`, one thread.

| id | gate |
| :--- | :--- |
| T1 | exit 0, every file, no temporary file left, no warning |
| T2 | a directory at the temporary names of `snapshot-A-1.dat` and `source-1.tec`, a previous `snapshot-A-1.dat`: exit 0, `[WARNING] OUTPUT/<file> was not written (status N)`, N > 0, once for each of the two; `snapshot-A-1.dat` the previous file, no `source-1.tec`, the other files T1's byte for byte |
| T3 | `atomic-output = false` with T2's directories: no warning, every file T1's, the directories untouched |
| T4 | every file limited to one byte less than T1's `outloc-A.dat` (`RLIMIT_FSIZE`, `SIGXFSZ` ignored): each file of T1 within the limit T1's; the larger snapshot (`snapshot-A-1`), grid and population files absent, one warning each; the larger exit record (`outloc-A`) cut at most at the limit, with a warning; no temporary file |
| T5 | `stepdrive popstat`: to `OUTPUT/p.part.bin` POPSTAT 0 and the file; to `OUTPUT/q.bin`, a directory, POPSTAT > 0 and the directory untouched; to `OUTPUT/r.bin` under T4's limit, smaller than `p.part.bin`, POPSTAT > 0 and no file; no warning in any of the three (the caller warns) |
| T6 | `popstat` on a deck with injection sites (`tools/make_box_case.py --nx 4 --ny 2 --nz 2`, four 401 cells, `parcels-per-cell = 3`, 20 parcels of A in `pop4.txt`, written by `check.py`), so the population file is version 4 (64-bit IDs, the sites): to `OUTPUT/p4.part.bin` POPSTAT 0, version word 4, more than 1024 bytes and a slot; to `OUTPUT/r4.bin` limited to 1024 bytes, inside its slots, POPSTAT > 0, no warning, no file |

Every file-size limit is at least 1024 bytes, and `check.py` refuses a smaller one before it starts the driver: under
1024 bytes the Intel OpenMP runtime cannot size its registration file `/dev/shm/__KMP_REGISTERED_LIB_<pid>_<uid>` and
leaves it empty, and a later program of the same user given that PID dies on it (SIGBUS), also when the test is killed
before it ends. The exits of `pop.txt` make T1's `outloc-A.dat` larger than 1024 bytes, and its parcels at rest make
`snapshot-A-1.dat` larger than `outloc-A.dat`.

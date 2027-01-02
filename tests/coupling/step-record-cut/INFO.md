# step-record-cut

A run continued from a binary population file (`read_population` before its first step) cuts its exit and release
records in place to what they were when the file was written (`write_population` records each record's length and a check of
its last bytes), then appends to them: a run saved at step k, carried on to step k + j and continued from the step-k
file writes each row once. Deck D (`tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1`: four 401 sites),
NoDrag, NoHeat, 3 stages, dt = 1.37e-3 s (a release at every site at every step, four exits at every step from step
11), one thread.

| id | gate | oracle |
| :--- | :--- | :--- |
| A | text and binary: `run 3 dt 40` against `out 3 dt 28 20 none 0 0 0` (the save at step 20, carried on to 28) continued by `run 3 dt 20 ... OUTPUT/popout.bin` | `outloc-A`, `injection-A` byte for byte; each record's notice ` [IGLOO] <file>: <n> rows after the restart state dropped (<b> bytes)` with n the one-go binary file's rows of steps 21-28 (by their time); binary: the rows past the recorded length are those the population's IDs give (an exit: live at the save or released after it; a release: released after it) and those of steps after 20 by their time; steps 21-28 each hold exits and releases; each record keeps its inode |
| Z | text and binary: `out 3 dt 15 5 number 0 0 0` (the population `popout-1.bin` at step 5, the exit record its header alone; exits at steps 11-15 after it) continued by `run 3 dt 35 ... OUTPUT/popout-1.bin` | A's identity; the exit length at the save the header's (binary: the header size its file holds; text: its two lines); the exit record's notice |
| G | A in text with two groups (`--families 2`) and the clock from 1e6 s, where `ES16.8E2` prints steps 20 and 21 alike; a binary twin shows exits of both groups at step 20 | A's identity |
| C | dt = 1e-4 s: 205 steps, then 4 more from the population (steps 206-209 write no row) | each record's bytes, modification time and inode unchanged; no notice, no warning |
| E | text and binary: a population written before any step (0 steps: no record of the run), leg A's text records at the paths | the continuation's records = the one-go run's (begun anew over the other run's files), one notice each ` [IGLOO] <file>: the population file records no row of it at the save: begun anew, the file there replaced` |
| O | text and binary, one chain: `out 3 dt 28 20 none 0 0 0` (s1 at step 20, carried on to 28); from s1 with `[IGLOO-IO] out-injection = off`, `run 3 dt 10` to s2; from s2 with it on, `run 3 dt 10` | the second leg leaves `injection-A`'s bytes, modification time and inode unchanged and s2 records s1's release length and check; the third leg's `injection-A` = the one-go file up to s1's length, then the rows a third leg from s2 writes with no release record at its path (after its header) |
| I | `run 3 dt 28 ... - --reread 28 <A's text population at step 20>` (a population read inside a run), then its population | each record's length and check those of its file as it stands, not the lengths of the file read |
| H | A's binary population read and written again (0 steps); the record section (`tools/step_tools.decode_pop`); the sections word of each kind of file | the same bytes; each length and check those of the one-go file (the CRC-64 of its last 4096 bytes up to the length, `step_tools.crc64`, its check value first); words 4 (no sites), 5 (sites), 6 (wall window), 7 (both) |
| M | two materials (A, B), binary, ballistic parcels toward a 301 wall: A's exits at steps 10 and 31, B's at 5 and 21 (B's record one row longer than A's at the save); `run 1 1e-5 40` against `out 1 1e-5 35 25 none 0 0 0` continued by `run 1 1e-5 15` | both exit records the one-go run's byte for byte; one notice, for `outloc-A.bin`; `outloc-B.bin`'s bytes, modification time and inode unchanged |
| M2 | M's carried run with `outloc-B.bin` cut 10 bytes short of its length at the save | the stop naming `outloc-B.bin`; `outloc-A.bin` (to cut, settled before B) with its bytes, modification time and inode unchanged |
| F | text and binary: A's carried run with step 15 limited to one byte past the smaller record's size before it (`stepdrive --fsize 15 L --fsize 16 -1`), so that neither record takes step 15's rows; the one-go run with `--sizes` | one cut-back warning per record at step 15; the save at step 20 records each record's length and check as its file stands (the one-go file's at step 20 without step 15's rows), not -2; the continuation's `outloc-A`, `injection-A` = the one-go files without step 15's rows, byte for byte |

RED: the library that keeps a failed step's bytes (F: the smaller record keeps one byte of step 15, the later rows
after it, the continued file not the one-go file without step 15's rows); IGLOO 2.5.0 (A, G, Z: the rows after the save twice; E: the other run's rows kept; H: no record section; M:
A's row of step 31 twice; M2: no stop); the cut left out (A, G); a file rewritten when nothing is to cut (C: a new
inode); a population without a record at the save read as a record to cut (E: the run stops); a population that
records nothing for a record still to cut (H: the round trip differs); material A's length taken for B (M: the
continuation stops on outloc-B.bin); a length at the header's end taken as no row's end (Z: the run stops); a
refusal checked while the records are changed (M2: outloc-A.bin cut before B's stop); a read inside a run that
arms its records (I: the read file's lengths saved); a record the run does not write saved as no record of the
run (O: s2 records -1, the third leg begins the release record anew, the first run's rows gone).

Not seen here: the refusals and a cut that cannot be made (`step-record-refuse`), a population of IGLOO 2.5.0
(`step-record-legacy`), block mode (`ta-rank-record-cut`).

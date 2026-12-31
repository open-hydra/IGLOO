# step-record-refuse

A continued run whose records do not match the population file read, or that it cannot read or cut, stops at its
first step, before it changes any file; a population file whose record section is broken is refused when
read; a record the save cannot read, or whose end is not a row's end, is saved with its length unknown (-2) and
appended to by the continuation; a refused read leaves no record armed. Deck D of `step-record-cut`, one thread; a seed `out 3 1.37e-3 28 20 none 0 0 0`
(text, and binary for R2b) holds the save at step 20 and the records of steps 1-28; each leg continues a copy of it.
A leg that stops: a non-zero exit, the message on stderr, `outloc-A` and `injection-A` each with its bytes,
modification time and inode unchanged (both have rows past their lengths: each would be cut).

| id | input | expected |
| :--- | :--- | :--- |
| R1 | `outloc-A.dat` cut 10 bytes short of the recorded length L | stop: `IGLOO: OUTPUT/outloc-A.dat holds <L-10> bytes, fewer than the <L> the population file recorded at the save (rows that never reached the disk, or another run's file): the record and the population file do not belong together (move OUTPUT/outloc-A.dat aside under a name not yet used: the continued run then begins it anew)` |
| R2t | the recorded length L - 1, its check that of the first L - 1 bytes | stop: `... the length the population file recorded at the save, <L-1> bytes, does not end a row of it: ...` |
| R2b | binary: L - 8 (a whole column short of a row), its check updated | R2t's stop |
| R3 | one digit of the last row before L changed | stop: `... its first <L> bytes are not those the population file checked at the save: ...` |
| R4 | `injection-A.dat` cut 10 bytes short of its length; the exit record, settled before it, to cut | the release record's stop; the exit record not cut |
| T1 | `outloc-A.dat` read-only | stop: `IGLOO: OUTPUT/outloc-A.dat cannot be written (status N): it is to be cut to the <L> bytes the population file recorded at the save (make it writable, or move it aside under a name not yet used: the continued run then begins it anew)` (skipped as root) |
| T2 | `injection-A.dat` read-only, `outloc-A.dat` (settled first, to cut) writable | the release record's stop; the exit record not cut (skipped as root) |
| Q | `outloc-A.dat` write-only during the continuation | stop: `IGLOO: OUTPUT/outloc-A.dat cannot be read (status N): a continued run checks it against the population file (make it readable, or move it aside under a name not yet used: ...)` (skipped as root) |
| N | both lengths -1 (no record at the save), the binary seed's `outloc-A.bin` beside the text records' paths | stop: `IGLOO: OUTPUT/outloc-A.bin holds exit records of this run in the other particle-format: ...`; no record written, the twin unchanged |
| P1 | the exit length -3 | refused when read: `has a record length below -2: -3` |
| P2 | the record magic changed to `IGLOOXXX` | `holds no records where its sections word puts them` |
| P3 | the file cut 8 bytes into the material's records | `ends before its last record` |
| P4 | 8 bytes appended | `holds bytes past its records` |
| U | text: the exit record made write-only after step 10 of a run saving there (`--after-step`); the mode restored, the run continued from step 10 | ` [WARNING] OUTPUT/outloc-A.dat: its length at the save is unknown (its sync failed (status N)): OUTPUT/popout-1.bin records none of it, and a run continued from it appends to the record as it stands` (with `atomic-output = true`, the default: the record forced to the disk first), `popout-1.bin` written, the exit length -2; the continuation's old-population warning once, `outloc-A.dat` appended to after its bytes, `injection-A.dat` = the one-go file (skipped as root) |
| Un | U with `atomic-output = nosync` (no sync at the save) | ` ... unknown (it cannot be read (status N)) ...`; U's continuation |
| Uh | `outloc-A.dat` cut to 10 bytes after step 10 (part of its header) | ` ... unknown (its last row is cut short) ...`, its length -2 |
| Ut, Ub | text (the last byte) and binary (8 bytes) of `injection-A` removed after step 10 | ` ... unknown (its last row is cut short) ...`, its length -2; the continuation appends to it after its bytes as they were, with the old-population warning; binary: `tools/igloo_particles` then refuses the continued file (it stays visibly broken) |
| Uf | the same cuts after step 9 of a 10-step run saving at step 10: step 10's rows go behind the cut row; the continuation | binary (ufb): off its row grid, -2 with the warning; the continued file = the file at the save + the rows a continuation with no record at its path writes = the one-go file without the 8 bytes cut; refused by `tools/igloo_particles`. Text (uft): its end a line feed, so the save does not see the cut row: its size and check recorded, no warning; the continued file = the file at the save + the continuation's rows = the one-go file without the cut row's line feed, exactly one line not of 13 fields (the cut row glued to the next: what a failed append leaves in a text record, the run's own, not the continuation's). uft pins that behaviour: it is the same before and after this change |
| V | `readstate` of the seed's population, then of it with 8 bytes appended (refused), then `--save` | the second read refused; the save's lengths -1, -1 |
| S | a read-only previous `outloc-A.dat`; a 2-step run, whose exit record cannot begin, saved at step 2; the file made writable, the run continued | the save's exit length −1, the previous file kept, one warning a step; the continuation's `outloc-A.dat` = the one-go file (no exit in steps 1-2), one notice of the file replaced (skipped as root) |

Each refusal's input passes the checks before it (R2's check matches its length, R3's length ends a row). RED: the
check of each line removed (its leg runs on and appends); a refusal checked while the records are changed (R4: the
exit record cut before the release record's stop); the writable check left out (T2: the exit record cut before the
truncate of the release record fails); an unreadable record taken for other columns (Q: another text); a record
whose end is not a row's end recorded at its size (Uh, Ut, Ub: a length recorded; Ufb: the continuation stops) or at the end
of its last whole row by the row grid (Ub: a length recorded; Ufb: the continuation's cut leaves a file the reader
takes whole, rows of other rows' bytes among them); an unknown length
written as -1 or not recorded (U, Ut, Ub); the record not synced at a save with `atomic-output = true`, or synced with `nosync` (U, Un: the other reason); the reader refusing -2 (U: the continuation refused); the armed records of
a read kept through a refused read (V: the first read's lengths saved).

Not reachable by a test: the stop after a `truncate` that fails (`IGLOO: <file> could not be cut to the <L> bytes ...
(status -1): the record is as it was`), since a record that cannot be written is refused before any change, and the
warning of a sync that fails after a good cut (` [WARNING] <file> was cut to the <L> bytes ..., but could not be forced
to the disk (status N)`): both need the file to change between the check and the cut, or the disk to fail. Not
pinned by a test either: the sync itself after a good cut (with `atomic-output = true`): no file shows whether it
was made.

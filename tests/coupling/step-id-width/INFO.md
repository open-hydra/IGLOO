# step-id-width

The ID column of a time-accurate run's text particle files (exit records, release records, snapshots) is 20 characters
wide: an ID prints whole and with a blank before it whatever its size. An 8-character column takes 7 digits with a
blank: an 8-digit ID fills it and is printed against the field before it (`0.113000E-1010000000`), so a reader that
splits a row on blanks gets one field too few; a 9-digit ID prints as asterisks. A run continued from files begun at
8 characters (IGLOO 2.3.0's) appends to them and keeps their rows.

Deck J (`tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1`, its four inlet cells 401, one site each), NoDrag,
NoHeat, N = 3, dt = 1e-4, one thread. A seed run of 50 steps writes `seed.bin` (version 4; every site released
r = 4 parcels); legs W read it with values replaced at `tools/step_tools.decode_pop`'s offsets.

| Leg | Expected |
|---|---|
| W1 | four parcels in flight given the IDs 9 999 999, 10 000 000, 99 999 999 and 100 000 000 (last ID given and ID base 100 000 000), `out 3 1e-4 250 50 number 0 0 0`: the first snapshot and the exit record hold the four |
| W2 | last ID given and ID base 9 999 995 - 4 r: the release record holds 9 999 996 to 10 000 003, the exit record 9 999 999 and 10 000 000 |
| W3 | W2 at 99 999 995 - 4 r: 99 999 996 to 100 000 003 |
| W (each) | text: every row splits on blanks into its file's columns, is as long as the wide layout (exit 152, release 178, snapshot 146 characters) and holds its ID right-justified in its 20-character column; binary: the ID descriptor `I20`, the text file's IDs in its order, `scripts/igloo_particles.py --to-tec` = the text file byte for byte |
| C1 | 2.3.0's text exit and release files (`fixtures/`), 200 more steps from its population file: 2.3.0's bytes kept first (its rows 140 and 166 characters), then rows at the wide layout, each split into its columns |
| C2 | the same in binary: the header 2.3.0's with the ID descriptor `I20` (no other byte changed), 2.3.0's rows kept, then the continuation's; read back whole and converted (`--to-tec`), every converted row at the wide layout, its ID the binary row's |
| C3 | C2 with 2.3.0's binary exit file read-only, so that its header cannot be widened: the run stops at the first step (`IGLOO: OUTPUT/outloc-A.bin cannot be written (status N): its header is to take this run's ID width, I20 (make it writable, or move it aside under a name not yet used: the continued run then begins it anew)`, a non-zero exit, no step logged), both files as they were |
| C4 | C3 with the release file read-only instead, the exit file (settled first) writable | the release file's stop; the exit file's header not widened |
| R1 | 2.3.0's binary exit file with the `bc` descriptor `I6` (a column other than the ID's differs): `holds no exit records of this run's columns`, the file untouched |
| R2 | its ID descriptor `I9`: the same |
| R3 | a text continuation beside 2.3.0's binary release file: `holds release records of this run in the other particle-format`, both files untouched |
| R4 | a binary continuation of 2.3.0's binary files beside its text release file: R3's refusal, the binary file's header not rewritten |

The fixtures are 2.3.0's own files: `make_fixture.py <stepdrive of IGLOO 2.3.0> <dir>` (deck J, 200 steps, text and
binary, one thread; the two runs' population files the same bytes) wrote them with IGLOO 2.3.0's tools and driver
(gfortran 12.2.1). md5: `half-2.3.0.bin` a3500743aa8824f071b580749f467fe3, `outloc-A-2.3.0.dat`
49ab7350f9ee7f53463fa451244aceca, `injection-A-2.3.0.dat` 181bbf51af10c36453a38e35af3ac8f8, `outloc-A-2.3.0.bin`
6ca5027455d54c964b9327fec6f63176, `injection-A-2.3.0.bin` 9d37d22670337c0b83741c7eb2bad9ca.

RED on the build before this case (8-character ID columns in a time-accurate run), 14 failures, the R legs' exit
code read as ctest sets `IGLOO_ERROR_STOP_RC` (the plant of the time-accurate condition counts the same 14): W1's
exit file 47 of its 60 rows split on blanks into one field too few (45 of them hold asterisks: the IDs from
100 000 000), its release file 100 of 100, its first snapshot 23 of 36; W2 40 of 60, 96 of 100, 16 of 36 (no
asterisk: 8-digit IDs printed against the field before them); W3 44 of 60, 100 of 100, 20 of 36; C1 and C2 no row
at 20 characters after 2.3.0's, C2's header not rewritten. R1 to R4 pass there: those refusals hold before this
change too, and stay.

Plants, each RED on this case:

| Plant | Failures |
|---|---|
| the time-accurate condition dropped (8-character columns when the step's files open and in the snapshot writer) | 14, those of the build before this case |
| 2.3.0's binary header not accepted | C2's continuation stops; R4 stops on the columns, not on the twin |
| the ID descriptor not rewritten | C2: the header 2.3.0's, the converted rows at 8 characters (4) |
| the twin check blind to an 8-character binary file | R3 runs and appends to the text release file |
| the descriptor rewritten ahead of the twin check | R4 leaves the binary release file changed |
| 2.3.0's header compared on its first 56 bytes (a header that differs in another column accepted) | R1 and R2 run and append to the exit file |
| the header that cannot be rewritten a warning, the run going on | no test: the write check refuses a read-only file first (C3); the stop stays for a file changed after the check |
| a header to widen left out of the write check before any change | C3: another stop text; C4: the exit file's header widened before the release file's stop |

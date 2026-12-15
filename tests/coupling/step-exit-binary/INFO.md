# step-exit-binary

The exit records of a time-accurate run with `[IGLOO-IO] particle-format = binary`: `OUTPUT/outloc-A.bin`, one
header (with the text file's zone line `Zone T="Mat A exits"`), its rows appended at each step's events. Deck R
(`../step-restart`'s `INPUT` and `pop.txt`; this case's `input.ini` adds `particle-format = binary`): parcels 3 and 5
leave through `x = 0.15` (bc 400) at steps 7 and 13.

| id | gate | oracle |
| :--- | :--- | :--- |
| X1 | `scripts/igloo_particles.py --to-tec` of the binary file is the text file of the same run (`OUTPUT/ascii/`) | byte equality |
| X2 | one header, its zone line, 2 rows | the file size `H + 2R`, the magic once |
| X3 | 10 + 10 steps through a binary population (`read_population`) append to the file: the one-go file | byte equality |
| X4 | a continuation onto a binary file of another stream stops: `holds no exit records of this run's columns` | exit code, payload, the file untouched |
| X5, X6 | the same onto X1's file with another material name (X5) or another column name (X6) | as X4 |
| X7 | a text run, then its continuation in binary (`OUTPUT/switch/`): stops, `holds exit records of this run in the other particle-format`, no binary file written | exit code, payload |
| X8 | a text run whose exit file then begins with another line, then its text continuation (`OUTPUT/textcont/`): stops with X4's payload | as X4 |

RED: the set-up refusing `particle-format = binary` in a time-accurate run (every leg); the header written again on a
continuation (X3: a second magic, rows misaligned); the continuation's layout not set (X3: `a parcel's rows do not
match the layout of its binary particle file`); the zone line left out of the header (X1: one zone per group in the
converted file); the header check dropped (X4: the run appends); a header check of the stream and row size alone (X5, X6: the run
appends to another material's file, or to other columns); no look at the other format's file (X7: the run starts a
binary file beside the text one); no check of a text file's header (X8: the run appends).

Not seen here: the values of the records (`step-restart`, `step-events-*` gate the text file, which X1 ties to the
binary one); a binary run continued in text (the same check as X7, the other way round).

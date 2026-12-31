# step-record-legacy

A run continued from a population file without the record section (IGLOO 2.5.0 and older) appends to its records as
they stand, with one warning per record file: ` [WARNING] <file>: the population file read records no length of it:
appended to as it stands, so its rows after the restart state, if any, stay in it twice (a population file written by
this IGLOO is cut exactly)`. The run is not stopped: a chain of runs goes on across the upgrade.

The fixtures (`make_fixture.py`, run with IGLOO 2.5.0's `stepdrive`, gfortran 12.2.1, one thread): deck D of
`step-record-cut` in text, `out 3 1.37e-3 28 20 none 0 0 0` (the save at step 20, the run carried on to step 28):
`popout-2.5.0.bin` (version 4, sections word 1), `outloc-A-2.5.0.dat`, `injection-A-2.5.0.dat`; the same run in
binary (`make_fixture.py <stepdrive> <out> binary`): `outloc-A-2.5.0.bin`, `injection-A-2.5.0.bin` (its population
is `popout-2.5.0.bin` byte for byte). Each byte comparison
has both sides written by the binary under test from the fixture's state.

| id | gate | oracle |
| :--- | :--- | :--- |
| F1 | text and binary: the continuation from the fixtures with the fixture's records at the paths (cont), `run 3 1.37e-3 20` | one warning per record file, no cut notice |
| F2 | each record of cont | the fixture's bytes unchanged, then the rows a continuation from the same population without records at the paths (bare) wrote after its two header lines |
| F3 | the fixture, the continuation's population | version 4, sections word 1; `cont.bin` holds the record section |
| F6 | the fixtures continued with `[IGLOO-IO] out-injection = off` | the release record's file unchanged (bytes, modification time, inode); the continuation's population records its length -2; one warning, for `outloc-A.dat` |
| F5 | text: the fixture's population continued for 0 steps, with its records at the paths and with none | both saves record -2 for both records; a continuation from either, the fixture's records at the paths: one warning per record file, both records cont's byte for byte |
| F4 | this IGLOO's population at step 20 of a one-go run, field by field | the fixture's version, sections word without bit 4, materials, groups, last IDs, slot counts, IDs, cells, birth records, ID bases, site keys and release counts; the reals are not compared (another compiler's build differs in their last bits) |

RED: the warning left out (F1); a population without the section read as a record to cut or to begin anew (F2: the
run stops, or the fixture's rows replaced); a population file whose fields differ from IGLOO 2.5.0's (F4); a record read without a length measured at a save before
the first step (F5: its file's size, or -1 without a file, recorded: the next continuation appends twice or begins it
anew); a record the run does not write measured at a save (F6: the
fixture's size recorded).

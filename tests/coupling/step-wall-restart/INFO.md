# step-wall-restart

The open wall window of a time-accurate run in the binary population file: with `[IGLOO-Erosion]`, `write_population`
writes the wall window (version 4, after the slots: the open window's and the last closed window's sums and durations) and
`read_population` restores them, so a restart writes the wall files of the uninterrupted run byte for byte. Deck and
`input.ini`: `../step-wall`'s (window 3: parcel 7 at step 11, parcel 8 and the three parcels of cell (1, 1) at step
12 (A), parcel 9 at step 14 (B)); the legs run at one thread. A duration is the sum of the window's steps; the driver
reads `dt` with the Fortran runtime's list-directed `READ`, so a stored duration is compared to 1e-14, not bit for bit.

| id | gate | oracle |
| :--- | :--- | :--- |
| R1 | the uninterrupted run: 20 steps, outputs after 5, 10, 15 and 20 | — (the reference) |
| R2 | a run of 12 steps that ends without a last write (killed after its population, inside window 3): `wall-1`, `wall-2` = R1's; its population file is version 4, its window 2 steps long holding the `M` and `M E` of parcels 7, 8 and the three of cell (1, 1) in their cells, its last window R1's window 2 | bytes; `ta_outputs` and `step_tools.decode_window`, 1e-13 (`M`), 1e-12 (`M E`), 1e-14 (durations) relative |
| R3 | R2 continued (`read_population`, outputs after global steps 15 and 20): `wall-3`, `wall` and both binary exit files = R1's, its final population = R1's | bytes |
| R4 | a run of 10 steps ending with its last write (window 2 closed): its `wall` = R1's `wall-2`; its population's open window empty | bytes; decode |
| R5 | R4 continued: `wall-3`, `wall` = R1's | bytes |
| R6 | R2's population rewritten as version 1 (`step_tools.to_version1`: the window cut off), continued: one notice `holds no wall window`, `wall-3` = the oracle's window of steps 13–15 only (parcel 9), `wall` = R1's | `ta_outputs.expected_wall`, 1e-12 relative |
| R7 | R4's population read and written out at once (no step, the run's last write): `wall` = R1's `wall-2` (the last closed window, from the file), one notice of a window without a step | bytes |
| R8 | R2's population with its wall face's last extent set to 2^30: the continuation is refused before any allocation of the file's shape | `does not fit this run's wall faces`, exit 1 |
| R9 | R2's population read by the same deck without `[IGLOO-Erosion]` (`OUTPUT/noero/`), 2 steps: its window is read past with one notice, no wall file is written, the population it writes is version 4 | `holds a wall window: read past`; decode |
| R10 | R2's population without its record section (`step_tools.without_records`), 8 bytes appended: refused | `holds bytes past its wall window`, exit 1 |
| R11 | the text `pop.txt` read by `read_population`, 5 steps, an output after step 5: one notice `holds no wall window: the wall window opens empty here`, `wall-1` = R1's | bytes |
| R12 | `fixtures/half12-2.5.0.bin` (`make_fixture.py`: R2's population written by IGLOO 2.5.0's `stepdrive`, gfortran 12.2.1: version 2, the wall window after the slots, no sites) continued as R3: no notice of a population without a window, `wall-3` = the oracle's window of steps 11–15 (the window read from the file), `wall` = its window of steps 16–20; never compared by bytes (the fixture is another compiler's state) | `ta_outputs.expected_wall`, 1e-12 relative (R6's tolerance: sums over the few parcels of a cell, of their constant `M`, `M E` over a duration read to 1e-14) |

RED: the population file without the window (R2's file has none, R3 misses window 3's first impacts in `wall-3`);
the window written and not read (R3); the shape of a face allocated from the file before it is compared with the run's
(R8: the allocation aborts or the read ends early, with another message); a window read past without a word (R9); the
end check's text of a version-1 file (R10); a text population read without a word while it empties the
window (R11); a version-2 file's window not taken (R12: `wall-3` lacks the impacts of steps 11-12); the last closed
window not read back (R7: zeros); the population written before
the writeout at a shared step (R4's population holds window 2 open, R5's `wall-3` counts it again: a coupler writes
the population after `writeout`).

Not seen here: a file of another mesh's wall faces (`readWindow` refuses it; no case); a version-2 file named by
`[IGLOO-Parameters] population` (the same read past as R9); a refusal that leaves the run's window half overwritten
(a refusal stops the run).

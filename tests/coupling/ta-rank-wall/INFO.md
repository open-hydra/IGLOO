# ta-rank-wall

The wall file and the population file's wall window of a time-accurate run in block mode, against the one-rank run
of the same mesh; the merged snapshot of a rank with no parcel and of a run with none.

Deck: `tools/make_box_case.py --blocks 2 --no-inlet --outlet-code 301 --gradient 1000` (the wall x = Lx on block 2;
the 4-block twin `--blocks 4`, the wall on block 4), `coupling/step-wall`'s `input.ini` with Stokes drag and Stokes
heat (binary particle files), `erosion/wall-flux`'s `phase.txt` (A 2 groups, B 1) and `properties.dat`; `pop.txt`: nine
parcels in every block aimed at the wall. Legs at 1 thread: 2 blocks at 1 rank and at 2 (map 0,1), 4 blocks at 1 rank
and at 4 (map 0,1,2,3): `stepdrive out 1 1e-5 75 50` (an output after step 50, the population file after step 75,
inside the second window), then 125 more steps continued from that file (outputs after steps 100, 150 and 200): the
second window holds steps 51-75 read back from the file and 76-100. A step of 1e-5 s is below every offer of these
parcels.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| W1 | every wall cell's printed values of `wall-1` … `wall-4.tec` | the 1-rank files | equal tokens, or `2 γ(n_c − 1)/(1 − γ(n_c − 1))` relative plus half a unit of the last printed digit and the read-back; `n_c` the cell's impacts in the window; exactly 0 where the 1-rank value is 0 |
| W2 | the closed window's raw sums in `popout-1` … `popout-4.bin` | the 1-rank files | spans bit for bit; sums within the same bound, no print rule |
| W3 | `tools/rank_compare.py --pop` on each leg's output: live slots, exit records, snapshots (one row per parcel, keyed), no rank's shard left | the 1-rank run | exact |
| O | each snapshot and exit file of both legs, byte for byte; non-vacuity: a snapshot pair of one group whose lower ID lies on a higher rank | the 1-rank files (slot order, ID order here) | equal bytes |
| W4 | the rank witness; non-vacuity on the 1-rank run: a nonzero wall value in two windows, an impact of a parcel started in another owner's block, an impact in the second window before the restart (the open window the file carries) | | |
| E1 | every parcel in block 1, one step of 1e-5 s, one output, binary and text: rank 1's snapshot shard holds no row | the 1-rank `snapshot-A-1`, `snapshot-B-1` | bytes; the row count of each material |
| E2 | every parcel 0.5 mm from the wall at 100 m/s, one step of 1e-5 s: all impact, the snapshot holds no parcel | the 1-rank files | bytes; no row |
| E3 | a parcel of each material just before the rank face at 100 m/s, one step of 1e-5 s: both handed over at the step's end (events ≥ 2), then the output | the 1-rank files | bytes; one row each |
| L | symmetry planes at y = 0 and y = Ly, text files, two steps of 1e-5 s: parcel 1 leaves through the wall in step 1 and frees its slot on rank 1; parcel 2, 0.5 mm before the rank face at 100 m/s along x and 19000 m/s along y, is handed into that slot at the step's end and lost in step 2 (four mirrors in a step) | the 1-rank exit file | bytes; bc 301 and 0, a hand-over at a step's end |
| R | text files: `run 1 1e-5 1` of the L deck's parcel 2 alone writes p2.bin at 1e-5 s; `run 1 1e-5 2 ... --reread 1 p2.bin` of parcel 1 alone, at 1 rank and at 2: parcel 1 leaves through the wall in step 1, p2.bin is read into its freed slot after it, parcel 2 is lost in step 2 | parcel 2's record of `run 1 1e-5 1 ... p2.bin` (a fresh read) | the row byte for byte; bc 301 with a face area, then 0 |

The snapshot's rows are in slot order at one rank and in (group, ID) order merged; in E1 and E2 the slots are in ID
order, so the merged file is the 1-rank file byte for byte.

RED: the wall sums not reduced across ranks (`mpi_sum_wall` emptied): W1 and W2 fail in the wall's cells; the
continued run without the non-root zeroing of the read window: the window doubles at 2 ranks (W2); the snapshot
shards not merged: W3 and E1-E3 fail on the shard lines and the missing snapshot; the merge one item short: E1 and E3
lose a parcel, E2's binary file its header; a hand-over that leaves the parcel on the sender: E3's merge stops on one
parcel in two shards (with that refusal removed too, E3's comparison finds the parcel held twice); the end-of-step
hand-over skipped: legs a and b stop, E3 hands no parcel at the step's end; the receiver's exit angle and face area
not cleared: L's exit file differs (parcel 2's record carries parcel 1's wall angle and face area); the same on a
population read (`readBinary`): R's read parcel's record carries the freed slot's face area, 0.100000E-03, at 1 and
2 ranks.

Measured, L: the 2-rank exit file is the 1-rank file byte for byte; parcel 1 bc 301, face area 1.0e-4; parcel 2 bc
0, angle and face area 0; one hand-over at a step's end. The rows are read by the layout's widths: parcel 2's speed,
18953.918057 m/s, fills its 12-character column. R: at 1 and 2 ranks two records, bc 301 (face area 0.100000E-03)
and 0 (face area 0), the second the fresh read's row byte for byte.

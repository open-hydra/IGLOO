# step-wedge-pop

The population files of a time-accurate run on an axisymmetric wedge. A parcel of a text file outside the sector is
turned into it at the read, position and velocity, with one notice per file; a binary slot outside the sector is
refused (the end of every step lies in the sector, so a run's own file never holds one); a restart through the binary
file continues the run bit for bit. Deck: `standard/swirl-wedge`'s, gas order 2, Stokes drag, no heat; parcels of
N = 1, d = 0.6 mm.

Checks: T1 `stepdrive pop`: a text file with T (r 0.507, azimuth 2.3 δ) and C (r 0.4, azimuth 0.2 δ): the notice
` [IGLOO] population file pop.txt: 1 parcels outside the wedge sector turned into it (position and velocity)` once;
the binary file holds T turned back by 2 sectors (position 1e-15 m, momentum 1e-15 of M|v|) and C as given (1e-15 m:
the text read's rounding); written again after its read, the same bytes. T2 that file with C's slot turned by +2 δ
(its x-y projection stays in cell row 11, 1.2e-2 m outside the k-plane): `stepdrive run` exits 1 on `[FAIL] IGLOO: the
population file OUTPUT/out.bin: parcel 2 of A lies outside the wedge sector, in cell (1,12,11,1) (a file of another
mesh?)` (the cell decoded from the slot); the untouched file runs. T3 one thread: 20 steps of two stages = 10 + 10
through the binary population (bytes of the end populations), three parcels that fold at most step ends.

RED, each defect planted in the code: without the text fold the parcel is kept outside the sector: a.bin holds
T at 2.3 δ, its read-back is refused (T1), and the notice is missing; without the binary band test the turned slot is
read (T2: exit 0); without the end-of-step turn the file after 10 steps holds slots outside the sector and the restart
is refused (T3).

What it cannot see: a text parcel whose turned x-y projection changes cell (T stays in row 16); a slot just outside
the band, within the sector tolerance (1e-12 m).

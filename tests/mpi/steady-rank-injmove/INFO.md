# steady-rank-injmove

A pinned parcel whose injection point lies in another rank's block, in steady block mode. The rank that owns the
parcel's pin block sets it up on the gas of its injection cell, locates it, and hands it at the end of the sweep to
the rank whose block holds its first cell, which goes on from there: no row on the first rank, the injection row
once.

Deck: `steady-rank-101`'s at gas order 1 (`tests/mpi/steady-rank-101/INFO.md`), driven by `blocksweep --shift-inj 13
0.0753425`: parcel 13, the centre inlet cell's of the 25, keeps its pin cell (block 1's inlet cell (1, 3, 3)) and its
injection point moves to x = Lx/2 + 0.137 dx = 0.0753425 m, inside block 2 (block 3 on the 4-block twin), its y and z
kept. K = 1 (parcel 13 handed at time 0, the others at the rank face), K = 3 on the twin.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| I | parcel 13's pin (`blocksweep --dump-pin`) | block 1's cell (1, 3, 3) at y = z = 0.025 m | another layout stops the check |
| conv, K, witness | as `steady-rank-101` | the 1-rank sweep | as there |
| moved | every leg's log: ` [IGLOO] 1 parcel(s) whose injection point lies outside its injection cell: given to the cell that holds it`; the 1-rank injection file: parcel 13's row at x = 0.0753425 m | — | present |

RED: the time-0 hand-over removed (the first rank integrates parcel 13 on block 2's zero gas): the exit, plane,
scatter and trajectory files, the deposits and the source field of sweep 2 differ.

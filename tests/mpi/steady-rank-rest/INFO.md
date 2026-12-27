# steady-rank-rest

Steady block mode with the Eulerian field of drops that come to rest, one across the rank face.

Deck: `tools/make_box_case.py --blocks 2 --no-inlet --ug 0` (the gas at rest, 600 K; the rank face at x = 0.075 m) with
`evaporation/euler-at-rest`'s input.ini (`out-file = ALL`, gas order 1, `mollify = off`, Stokes drag, the Stokes heat
law, the d² law with Stefan blowing: an 80 µm drop at 300 K keeps its temperature and d² falls linearly whatever its
speed, t_life = 99.215 ms) and two database streams of 10⁻⁴ kg/s, both pinned on rank 0:

- A at (61.5925, 13.7, 36.37) mm along +x at 1 m/s, in block 1: Stokes drag slows it as v = s (1 − t/t_life)^a,
  a = t_life/τ₀ = 1.70, so it stops s t_life/(a + 1) = 36.7 mm on, in block 2, handed over at the face;
- B at rest at (103.7, 26.37, 36.37) mm, in block 2, handed over at time 0: its path is exactly zero, so each of its
  segments deposits its count and mass by residence time with no path to weigh by.

K = 1, two hand-overs per sweep. `blocksweep --gas INPUT/solfile.tec --deposits --sweeps 3` at 1 rank and at 2 (map
0,1), 1 thread.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, witness | sweeps 2 and 3 at 2 ranks against the 1-rank sweeps (`tools/steady_rank.py`, `compare`): every particle file, the source field and the Eulerian field per cell; the hand-over line 2 × 3 = 6, its most of one parcel K = 1 | the 1-rank sweep | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`); the Eulerian field by `compare_eul`'s bound |
| Z | each drop's field (its cells by row: A j = 2, B j = 3), every sweep at 1 rank and sweeps 2 and 3 at 2 ranks: Σ n_p V = ṅ t_exit and Σ ρ_p V = ṅ (2/5) m₀ t_life (1 − (1 − t_exit/t_life)^2.5), t_exit the drop's exit record; B's field in one cell, A's in cells of both blocks | the d² law (`evaporation/euler-at-rest`'s closed forms) | 10⁻¹² + 10⁻⁸ (the exit time's 9 digits); 10⁻⁸ |

Measured: at 2 ranks sweep 1 differs from the 1-rank sweep in 4 of 4 particle files; sweeps 2 and 3 every particle
file and source cell the 1-rank sweep's, the euler field's 1500 cells × 6 variables printed alike (N = 21 deposits),
a nonzero density in 6 of rank 0's 750 cells and 11 of rank 1's (A's 16 cells, B's 1), 1483 cells without one; 6
hand-overs, the most of one parcel 1. Z, every sweep and leg: A exits at 99.2154181 ms, Σ n_p V / ṅ t_exit − 1 =
3.2e-11, Σ ρ_p V / the d² law − 1 = 1.0e-11; B exits at 99.2154184 ms, 1.2e-10 and 2.5e-11.

RED: on the library without the deposit of a segment with no path (the at-rest fix reverted): B's field is empty, Σ n_p
V = 0 against ṅ t_exit = 1.2546e4, at 1 rank and at 2. No Eulerian deposit from a continued parcel: at 2 ranks 11
Eulerian deposits against 21, 40 cells × variables beyond the bound, A's field only its 6 cells before the face (Z:
Σ n_p V / ṅ t_exit − 1 = −0.845, Σ ρ_p V −0.657); B, handed at time 0 and not continued, deposits. The piece cut at
the face deposited twice: 22 deposits, ρ and n of A's cell before the face twice the 1-rank values, Z: A's Σ n_p V +3.2
%, Σ ρ_p V +6.5 %. The arrivals' moments not summed over ranks: the counts equal, 43 cells × variables beyond.

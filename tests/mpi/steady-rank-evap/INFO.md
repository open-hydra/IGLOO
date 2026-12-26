# steady-rank-evap

Steady block mode with a two-temperature liquid (P2T): the trajectory rows carry the surface temperature, which reads
the gas of the row's cell.

Deck: `tools/make_box_case.py --blocks 2 --kt 0.5` (parcels injected at half the gas temperature; the twin `--blocks
4`), `evaporation/temp-relax-p2t`'s input.ini and phase file (`liquid-conduction = P2T`; a saturation pressure of 0,
no evaporation), a plane at x = 0.1 m, `time-end = 0.014` s, `mollify = off`. K = 1; K = 3 on the twin. `-ord2`: gas
order 2.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`): from sweep K + 1 on every particle file and the source field the 1-rank sweep's; sweeps up to K by the hand-over rule; the hand-over line | the 1-rank sweep | as there |
| B | `-ord2`: the 2-block legs in text and with `particle-format = binary` | the 1-rank file | byte for byte, sweeps 2-4 |
| S | the 1-rank trajectories carry the surface-temperature column and it varies along a path | — | a change above 0 |

Measured: K = 1 at 2 ranks (25 paths), K = 3 at 4 ranks; 100 and 225 hand-overs; the surface temperature changes by
up to 265.981 K along a path; B (`-ord2`): 6 binary particle files per sweep, 0 differ.

RED: the receiver not resuming the stopped iteration's tail: K sweep 1, 31 rows where the rule gives 30 of 53; the
scatter accumulator restored one unit in the last place off: B, the binary scatter file differs in sweeps 2-4, every
text file passes (the gas sample not restored passes: the receiver's own sample has the same bits here).

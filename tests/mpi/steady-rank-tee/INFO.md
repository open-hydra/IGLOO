# steady-rank-tee

The steady sweep in block mode at gas order 2 where one face meets the blocks of two other ranks, against the one-rank
sweep of the same mesh, at 1 thread. The run and its rules are `tools/steady_rank.py`'s (see `steady-rank-101`).

Deck: `tools/block_run.lattice_deck`'s tee: block 1 (4 × 8 × 4 cells of 0.01 m) has blocks 2 (rows 1–3) and 3 (rows
4–8) behind its face 2, blocks 2 and 3 meet at y = 0.03 m; a gas that differs in every cell (`lattice_gas`: U = 10 + 3 t, V = 1.5 s, W = 0.5 t m/s, T = 600 + 1000 x + 2000 y²
+ 50 t K, s and t two sines of the cell centre); a 401 inlet on block 1's face 1 (32 cells); `standard/drag-stokes`'s `input.ini` at gas order 2,
`mollify = off`. `blocksweep --gas INPUT/solfile.tec --deposits --poison --sweeps N`: after each `reset_state` the gas
of every block another rank owns set to 1e30 (no rank reads it).

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv | 3 ranks (map 0,1,2), K = 2 (a parcel through 1, 2 and 3), 4 sweeps; 2 ranks (map 0,1,1), K = 1: from sweep K + 1 on the exit, scatter and trajectory files, the deposits and the source field | the 1-rank sweep | as `steady-rank-101` |
| K | sweep K differs; the witness's most of one parcel | the 1-rank sweep; K | at least one file differs; equal |
| shared | root's line of items sharing a parcel key, one per sweep | — | 0 from sweep K + 1 |
| G | 3 ranks, the gas with U × 1.02 on sweep 1 and the file's after (`--gas-ramp 1 0.02`), 5 sweeps | the 1-rank sweeps on the file's gas | sweeps 4 = M + K + 1 and 5 by the conv rules; sweep 3 differs |

RED: the exchange skipped at the second sweep (the values received at the first used again): G from sweep 4.

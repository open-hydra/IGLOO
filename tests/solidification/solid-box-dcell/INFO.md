# INFO — solidification/solid-box-dcell (print-dcell rows at crossings only; e2e)

## What it verifies
`[IGLOO-IO] print-dcell = 1` writes a trajectory row at every cell crossing, at injection and at the exit, and at no
other segment end — also when the nucleation ends a segment inside a cell. `solid-box`'s case (`bc.txt`,
`properties.dat` and the box gas symlinked; no planes) with `T-nuc` set from the closed form so that the nucleation
point lies `δ = 10 µm` (20 print quanta) before a crossing: the face `x = 15 dx = 0.0375 m` at gas order 1 (this run,
`T-nuc = 1865.336764 K`), the dual face `x = 15.5 dx` at gas order 2 (`check.py` runs it into `ref-ord2/` with its own
`phase.txt`, `T-nuc = 1850.554297 K`).

**How the capped segment is forced.** The solver step that crosses the face crosses the nucleation point too. The
crossing interrupts the step and the segment retries it on refined steps, its end capped at 20 of them; the refined
steps meet the nucleation before the face, the event ends the segment there, inside the cell and short of its own
end. Such a segment is not residency, and it crosses no cell. Measured on the base by moving the nucleation point
`δ` before the face: one row at the nucleation point on 25 of 25 parcels for `δ` from 1e-6 to 3e-4 m at gas
order 1 (8 to 25 of 25 at order 2), none at 1e-3 m (the nucleation is then reached by a step before the crossing
step). `δ = 10 µm` sits 30 times inside the upper end.

| id | gate | tolerance | measured |
|---|---|---|---|
| N1 | each parcel's rows: the injection row at `x = 0`, the exit row at the outlet `x = 0.15 m`, `x` strictly increasing, every row between on a crossing — order 1: the 59 faces `k dx`, 61 rows; order 2: every dual face `(k + 1/2) dx` once and, where the parcel's dual cell touches the block boundary, faces `k dx` | half the F12.6 quantum (5e-7 m) | 25/25 parcels at both orders; 1525 and 1958 rows |
| N2 | the plateau starts at the crossing after the nucleation: the first plateau row at `x_n + δ`, its `f = f0 + s δ`, the row before it liquid | `x` half the F12.6 quantum; `f` the F10.6 print plus `s` times the `x` print plus the chord of a refined step (a tenth of a cell transit): 1.14e-5 (`s δ = 1.90e-4`) | 25/25 at both orders, `f` within 1.2e-7 |

`T-nuc` of `INPUT/phase.txt` is checked against the closed form (`x_n = L_l ln[(T_0 − T_g)/(T_n − T_g)]`, `L_l =
0.10637 m`) before the gates.

## RED
| mutation | what fails |
|---|---|
| a capped segment (one that crossed no cell) keeps the residency count at zero and the row condition reads the zero as a crossing (IGLOO 2.0.0–2.0.1) | N1: a row at the nucleation point (`x = 0.037490`, `f = f0`) on 25 of 25 parcels at order 1, (`x = 0.038740`) on 24 of 25 at order 2 |

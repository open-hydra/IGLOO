# step-wall-faces

The wall file of a time-accurate run with `[IGLOO-Erosion]` when the wall faces are not one face of one block: two
wall faces on two blocks, one of them a side face (`y = 0`) and the other on a block whose indices run against the
global axes, and a planar 2-D deck. Each impact is booked on the cell of the face it crosses; `wall.tec` gives per
cell `g-<mat>` = Σ M / (A Δt), `g-ero` = Σ M E / (A Δt) and `rdot` = `g-ero` / wall density, with E taken at the angle
from that face's own normal. The oracle places every wall cell by the nodes the wall file writes, so it carries no
convention of face or cell indices.

Fixtures (`tools/make_box_case.py`, `drag-stokes`'s uniform gas, `properties.dat` of `infrastructure/two-mat`, the
phase file of `erosion/wall-flux`: A in two groups, B in one):

- `INPUT`: `make_box_case.py INPUT --blocks 2 --rotate2 y --no-inlet --outlet-code 301 --nx 16 --ny 5 --nz 5`, then
  block 1's face-3 records of `bc.txt` (`y = 0`, 40 cells) written 301 instead of 400: x[0,0.15] y[0,0.05] z[0,0.05]
  in two blocks of 8 x 5 x 5 cells joined at `x = 0.075`, block 2 rotated 180° about y (its face 1 is `x = 0.15`).
  Wall faces: block 1's `y = 0` (cells 9.375 x 10 mm) and block 2's `x = 0.15` (10 x 10 mm).
- `INPUT-2d`: `make_box_case.py INPUT-2d --no-inlet --outlet-code 301 --nx 15 --ny 5 --nz 1`: a one-layer box 0.05 m
  thick (planar 2-D), face `x = 0.15` coded 301 (cells 10 x 50 mm).

`pop.txt` (straight lines: `NoDrag`, `NoHeat`): A (group 1) reaches block 1's `y = 0` face at step 4 at 83° from the
face, B at step 11 at 7° (below Neilson-Gilchrist's α0 = 18°); A (group 2) reaches block 2's `x = 0.15` face at step
4, B at step 15 after crossing from block 1; A leaves through block 2's `y = 0` face (400: no impact) at step 12.
`pop-2d.txt`: A and B reach the 2-D box's wall at steps 4 and 12. `input.ini`: `../step-wall`'s. One stage,
`dt = 1e-4`, 20 steps, the run's last write after step 20: one window of 2e-3 s.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| F1 | 3-D: the zones of `wall.tec` are B1F3 and B2F1; per cell the four columns; the cell areas | the straight lines of `pop.txt` (crossing point, angle from the face's normal) through `ta_outputs.erosion_ratio`; the areas of the fixture (9.375e-5 and 1e-4 m²) | 1e-12 relative; exactly 0 in the cells no parcel reaches |
| F2 | 3-D: per cell `g-<mat> A Δt` = Σ `M` of the binary exit records with bc 301 lying in that cell; every such record lies in a wall cell | the run's own exit records | 1e-13 relative |
| F3 | 2-D: the zone B1F2, its cell area 5e-4 m² (the layer's thickness, not a unit depth), F1 and F2 on `pop-2d.txt` | as F1 and F2 | as F1 and F2 |
| F4 | 3-D, 10 steps: the population's window holds faces (1, 3) and (2, 1); rewritten with its first face twice and without the second, the continuation is refused | `names a wall face twice`, exit 1 | |

RED: the impact angle taken from the x axis whatever the face (F1: B1F3's `g-ero` and `rdot`); every impact on block
2 booked on block 1's wall face (F1 and F2: B2F1 empty, B1F3 carrying them); a window whose faces are only counted
(F4: the file is taken, block 2's face keeps the window it had).

Not seen here: a 103 or 104 wall; a wall face of a chimera (102) or periodic (201) block; an axisymmetric deck (a
time-accurate run refuses one); thread counts (`../step-wall` W6, W8).

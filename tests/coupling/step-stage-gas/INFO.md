# step-stage-gas

Which gas a stage reads. The deck (`INPUT/`, written by `tools/make_box_case.py INPUT --blocks 2 --periodic-y
--no-inlet --nx 12 --ny 4 --nz 2 --ug 0 --u2 -2 --gradient 1e4 --wave-y 50 --wave-phase 1.5707963267948966`, then
`phase.txt` and `properties.dat` linked to `../../../common/`) is two blocks of 6 x 4 x 2 cells joined by 101 at
x = 0.075, 201 on the y faces; the gas is at rest in block 1 and at u = -2 m/s in block 2, and T = 600 K + 1e4 K/m x +
50 K cos(2 pi y/L_y + pi/2), so that every face the parcels cross changes the gas. Stokes drag, Nu = 2 heat, 20 um
parcels.

- R, gas order 1, `stepdrive run p dt 3` for (p, dt) = (2, 5e-4), (3, 1e-3): four parcels against a replica of the
  rows in which each stage takes the gas of the cell that holds its input state (`tools/step_tools.stage_gas_leg`),
  position, velocity and T to 1e-12. Parcel 1 has stage states past the 101 face, parcel 2 past the 201 face,
  parcel 3 in the next cell of its block; parcel 4 stays in its cell. No stage state lies on a face. The replica with
  the gas of the step's start cell moves parcels 1-3 by 4.5e-3 to 0.25 (the check would see it).
- O, gas order 2 (written to `OUTPUT/ord2/`): one parcel at (0.03, 0.02, 0.02) moving along x through T_g = c + G x,
  which the dual-cell interpolation reproduces exactly; the error of T at t = 1e-3 s against the exact solution of
  the drag and heat equations, ratios 2.010/2.005, 4.018/4.009, 8.004/8.002 for p = 1, 2, 3 (windows [1.95, 2.05],
  [3.8, 4.2], [7, 9]).

RED: `locateStage` returning the start cell past a 101 or a 201 face: R fails for parcels 1 and 2 (v by 0.10 and
0.25, T by 4.5e-3 to 1.4e-2), passes for 3 and 4, O passes. Every stage reading the gas of the step's start
(cell and position): R fails for parcels 1-3, O's ratios fall to 2.05/2.03 (p = 2) and 2.008/2.004 (p = 3).

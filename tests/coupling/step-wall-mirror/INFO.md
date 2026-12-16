# step-wall-mirror

The wall impact of a time-accurate parcel that crosses a symmetry plane, or the two planes of a corner, and then a
wall in the same step. At the end of the step the parcel takes the mirror image of its end state at each plane; the
step's chord goes on from its crossing of the plane, mirrored, with the velocity interpolated there and mirrored, so
the wall crossing found after the planes is that of the trajectory folded by them, and the impact velocity is
interpolated along the chord as for a parcel that meets no plane. `stepdrive impact` runs one step, then `writeout`
(the wall file), and prints per slot freed by an exit its exit code and cell, position and impact velocity.

Decks (`tools/make_box_case.py`, built in `OUTPUT/`): x[0,0.15] y[0,0.05] z[0,0.05], 3 x 2 x 2 cells, face
`x = 0.15` a wall (301), face `y = 0` a symmetry plane (300; deck `plane`) and face `z = 0` too (deck `corner`: its
records rewritten 300); gas at rest along y and z (2 m/s along x), so the mirror image of a trajectory about a plane
is a trajectory. Phase file of `step-wall-faces`, properties of `infrastructure/two-mat`, `[IGLOO-Erosion]` of
`../step-wall` (A: Oka, B: Neilson-Gilchrist). Every leg reaches the wall from its step-start cell.

- `pop-plane.txt` (NoDrag, 1 stage, dt 1e-3): A with no plane, A after the plane y = 0 (impact at 63.4° from the
  face), B after it (33.6°).
- `pop-corner.txt` (NoDrag, 1 stage, dt 1e-3): A with no plane, A after y = 0 and then z = 0 (60.8°), B after y = 0
  and then z = 0 (31.4°), A after z = 0 and then y = 0 (29.0°).
- `pop-stokes.txt` (Stokes, 3 stages, dt 2.5e-3, dt/tau 0.31, deck `corner`): A with no plane, A after y = 0, its
  twin, A after z = 0 and y = 0, its twin; a twin starts at its parcel's unfolded image translated into the box and
  meets no plane.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| M1 | NoDrag: exit code 301, the wall cell, the impact position and velocity, every parcel | the straight line folded by the planes it crosses | 1e-10 m; 1e-12 of \|v\| (measured 7e-13 m, 2e-16) |
| M2 | NoDrag: `wall.tec` per cell, `g-A`, `g-B`, `g-ero` | M and M E at M1's impacts over the step (Oka, Neilson-Gilchrist) | 1e-12 relative (measured 9e-16) |
| M3 | Stokes: the parcels after one and two planes against their twins | the twin's impact velocity; its position less the translation | 1e-10 of \|v\| and 1e-10 m (measured 2e-16, 6e-13 m) |
| M4 | Stokes: every impact velocity | the exact relaxation at the exact crossing | twice the leading term of the chord's error, \|v0 - u_g\| h^2 θ(1 - θ)/2 \|u_gx/v0x\| (h = dt/tau, θ = t_c/dt): 0.041 to 0.055 m/s; measured 0.020 to 0.026 m/s, 0.48 of it |

M4's bound: to first order in h the crossing lies at the chord fraction θ + θ(1 - θ)(h/2)(v0x - u_gx)/v0x, and the
velocity interpolated there misses the exponential's by \|v0 - u_g\| h^2 θ(1 - θ)/2 \|u_gx/v0x\|, second order in dt
(measured 0.96 of it); the step's end velocity misses it by about (1 - θ) h \|v0 - u_g\|, 1.6 to 2.2 m/s here. The
parcels that meet no plane give the same impact bytes with the chord of the boundary cell's centre.

RED, the chord after a plane from the boundary cell's centre with the start velocity unmirrored: the impact of A after
y = 0 lies 8.5e-3 m off with v_y 2.2 m/s for 20 (86.9° for 63.4°), after the corner 8.5e-3 m off with v_z -10 m/s (the
wall met before the second plane; 75.6° for 60.8°); g-ero 31 to 34 % low; the B parcels and the A parcel that meets z
= 0 first end without an impact (bc 0: their chord from the centre crosses a cell face before the wall); under Stokes
4.3 and 7.1 m/s off the exact velocity (94 and 129 times the bound), their twins 0.36 and 0.42 of \|v\| and 7e-3 m
apart. The chord's start velocity mirrored for every parcel, a plane where there is none: every leg fails M1 and M4
(the parcels with no plane 0.24 and 0.12 of \|v\|). The impact velocity after a plane taken as the step's end
velocity: NoDrag passes (a constant velocity), Stokes fails M4 (1.4 and 1.8 m/s for bounds of 0.045 and 0.055) and M3
(0.11 and 0.09 of \|v\|). The chord after a plane from its crossing with the step's start velocity mirrored: NoDrag
passes, Stokes fails M4 (0.44 and 0.54 m/s, 9.8 times the bounds) and M3 (0.031 and 0.027 of \|v\|).

Not seen here: a chord that crosses a cell face before the wall (such a parcel ends without an impact, bc 0, in the
end-of-step walk; every leg here meets the wall from its step-start cell); more than three boundary faces in one step
(the walk takes three rounds: three planes and then the wall end with bc 0); gas order 2; a 200 face that is not a
wedge; thread counts (the case runs at 4 threads; `../step-wall` W6).

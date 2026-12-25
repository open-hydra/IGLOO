# step-wall-mirror

The wall impact of a time-accurate parcel that crosses a symmetry plane, or the two planes of a corner, and then a wall
in the same step; and the face a parcel meets after three planes. At the end of the step the parcel takes the mirror
image of its end state at each plane; the step's chord goes on from its crossing of the plane, mirrored, with the
velocity interpolated there and mirrored, so the wall crossing found after the planes is that of the trajectory folded
by them, and the impact velocity is interpolated along the chord as for a parcel that meets no plane. `stepdrive impact`
runs one step, then `writeout` (the wall file), and prints per slot freed by an exit its exit code and cell, position
and impact velocity.

Decks (`tools/make_box_case.py`, built in `OUTPUT/`): x[0,0.15] y[0,0.05] z[0,0.05], 3 x 2 x 2 cells, face
`x = 0.15` a wall (301), face `y = 0` a symmetry plane (300; deck `plane`) and face `z = 0` too (deck `corner`: its
records rewritten 300); gas at rest along y and z (2 m/s along x), so the mirror image of a trajectory about a plane
is a trajectory. Phase file of `step-wall-faces`, properties of `infrastructure/two-mat`, `[IGLOO-Erosion]` of
`../step-wall` (A: Oka, B: Neilson-Gilchrist). Every leg of M1 to M4 reaches the wall from its step-start cell.

- `pop-plane.txt` (NoDrag, 1 stage, dt 1e-3): A with no plane, A after the plane y = 0 (impact at 63.4° from the
  face), B after it (33.6°).
- `pop-corner.txt` (NoDrag, 1 stage, dt 1e-3): A with no plane, A after y = 0 and then z = 0 (60.8°), B after y = 0
  and then z = 0 (31.4°), A after z = 0 and then y = 0 (29.0°).
- `pop-stokes.txt` (Stokes, 3 stages, dt 2.5e-3, dt/tau 0.31, deck `corner`): A with no plane, A after y = 0, its
  twin, A after z = 0 and y = 0, its twin; a twin starts at its parcel's unfolded image translated into the box and
  meets no plane.

Three planes (M5 to M8): decks `tri-wall`, `tri-out` and `tri-per`, the corner deck with `y = 0.05` a symmetry plane
too and `x = 0.15` a wall 301, an outlet 400 or a 201 pair with `x = 0`; `x = 0` and `z = 0.05` outlets. One parcel a
run, one stage, dt 1e-3, Stokes (dt/τ 0.011, 0.014 for B), d 1e-4 m (B 1.5e-4 m), N 1000. After the third plane the
walk goes on once more from it, and the face it meets there is met as on any pass. The closed form folds the chord
x0 → x0 + dt v0 at each plane it meets, the velocity linear along it from v0 to v0 + dt (u_g − v0)/τ, and moves it by
the period at a 201 face. Legs:
- E1, three planes then the wall: a; b without drag (constant velocity); d the crossing on the line between two wall
  cells; e a start on `y = 0` moving out (a plane at fraction 0); f material B; g a start on `z = 0` moving in, `y = 0`
  met twice.
- E2, three planes then the outlet: a; b the crossing on the line between two cells; c `z = 0` first.
- E3, a fourth plane: a; b with an exit after it; c with a wrap before it; d a start on `y = 0`.
- E4 (`tri-per`), a wrap after three planes: kept (a; b a start on `y = 0`; c the wrap on the line between two cells;
  e the wrap before the third plane), d then the outlet `z = 0.05`. K3 kept after three planes (`tri-wall`).

Starts on a plane (M9), moving out, the image of the end in no cell: one parcel a run, one stage, dt 1e-3, A, d 1e-4
m, the closed form folding the chord as in M5. A start past a plane by at most the clamp's tolerance t (the larger of
the cell's containment band, 1e-12 of its span or at least 64 eps of its largest coordinate, and 1e-12 m plus 64 eps
of that coordinate) crosses it at its start. Legs:
- R1 to R4: the plane deck with its nodes and gas velocity rotated by R(0.37, 0.61, -0.23) (`deck-rot`), the start
  the rotated point 3e-14 m past `y = 0`: R1 and R2 then the wall, R3 then the outlet `y = 0.05`, R4 R1 under Stokes.
- S1 and S2: the plane deck, the start 1e-16 m and 0.98 of the cells' band (6.0e-14 m) past `y = 0`; S3: the plane
  deck scaled by 100 (`deck-big`, cells of 6.1 m span, band 6.1e-12 m), half the band past `y = 0`, beyond the
  set-back. The closed form of R and S starts at the start's foot on the plane.
- E1c (`tri-wall`, z0 + 3e-14 m) and C2 (`corner`, z0 - 3e-14 m): beside the edge `y = z = 0`, on the side where the
  walk meets the second plane at its start.
- C60: the corner deck sheared so that its planes meet at 60° along the x axis (`deck-c60`, faces plane, face cells'
  areas unchanged), the chord through the edge, then the wall: the restart 1e-12 m inside one plane lies 5e-13 m past
  the other; the unfolded chord ends in the copy of the corner past the edge, which three mirrors take back, the
  closed form the reflection about the line at 120°.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| M1 | NoDrag: exit code 301, the wall cell, the impact position and velocity, every parcel | the straight line folded by the planes it crosses | 1e-10 m; 1e-12 of \|v\| (measured 7e-13 m, 2e-16) |
| M2 | NoDrag: `wall.tec` per cell, `g-A`, `g-B`, `g-ero` | M and M E at M1's impacts over the step (Oka, Neilson-Gilchrist) | 1e-12 relative (measured 9e-16) |
| M3 | Stokes: the parcels after one and two planes against their twins | the twin's impact velocity; its position less the translation | 1e-10 of \|v\| and 1e-10 m (measured 2e-16, 6e-13 m) |
| M4 | Stokes: every impact velocity | the exact relaxation at the exact crossing | twice the leading term of the chord's error, \|v0 - u_g\| h^2 θ(1 - θ)/2 \|u_gx/v0x\| (h = dt/tau, θ = t_c/dt): 0.041 to 0.055 m/s; measured 0.020 to 0.026 m/s, 0.48 of it |
| M5 | an exit after three planes (E1, E2, E4d): one exit record and one IMPACT line, the code, the face cell (either on the line between two), the record's point, alpha, Af and \|u_p\| (the step's end speed), the impact velocity; no `no cell holds` warning | the folded chord's crossing, its velocity there | point 3 δ/cos α, alpha 3 δ/L (δ = 1e-12 m, α the chord's angle from the face normal, L the chord from the third plane, or from a periodic face after it, to the end image: 5.6e-12 to 7.9e-12 m, 2.6e-9 to 3.9e-9 degree), Af and \|u_p\| 1e-12 relative, the impact velocity 1e-12 of \|v\| (measured at most 0.13 and 0.29 of the point's and the angle's bounds, 2e-16, 9.2e-14) |
| M6 | E1's `wall.tec`: the booked cell's `g-<mat>` and `g-ero`, 0 elsewhere | M/(Af dt) and M E/(Af dt) at M5's closed form | 1e-12 relative (measured 2.7e-13) |
| M7 | kept after three planes (E4, K3): the end and its velocity, no warning | the folded end, moved by the period | 1e-12 m, 1e-12 of \|v\| (measured 1.4e-17 m, 1.2e-16) |
| M8 | a fourth plane (E3): one exit record bc 0, no IMPACT line, the warning's count 1 | the image after the fourth plane | 1e-12 m (measured 1.4e-17 m) |
| M9 | a start on or past a plane, then an exit (R, S, E1c, C2, C60): M5's assertions | the folded chord (R, S from the start's foot), C60 the reflection at 120° | point npl (δ + t)/cos α, alpha npl (δ + t)/L (t 1.0028e-12 m, 6.1e-12 m on `deck-big`): 2.2e-12 to 1.1e-11 m, 9.1e-11 to 9.4e-9 degree; Af and \|u_p\| 1e-12 relative, the impact velocity 1e-12 of \|v\| (measured 1.3e-13 to 8.1e-13 m, 5.8e-11 to 1.2e-9 degree, 4.5e-16) |

M4's bound: to first order in h the crossing lies at the chord fraction θ + θ(1 - θ)(h/2)(v0x - u_gx)/v0x, and the
velocity interpolated there misses the exponential's by \|v0 - u_g\| h^2 θ(1 - θ)/2 \|u_gx/v0x\|, second order in dt
(measured 0.96 of it); the step's end velocity misses it by about (1 - θ) h \|v0 - u_g\|, 1.6 to 2.2 m/s here. The
parcels that meet no plane give the same impact bytes with the chord of the boundary cell's centre.

M5's bounds: the walk restarts each pass 1e-12 m inside the plane it mirrored at (with the crossing's velocity); the
end image is exact. A chord that ends on the folded line and starts δ off it stays within δ of it, a mirror keeps the
distance of a point of its plane to the line, and the restart adds 1e-12 m: the start of the chord after the k-th
plane lies at most k 10⁻¹² m off, whatever the planes' angles. The last chord turns by at most 3 δ/L (L measured
from the third plane, or from a periodic face after it, which only shortens it: E4d), and its crossing moves on the
face by at most 3 δ/cos α (5.6e-12 to 7.9e-12 m on these legs). Faces between two cells move
the start along the chord, off it by nothing. Kept ends and the images after a fourth plane are the end state
mirrored and moved by the period, exact up to rounding.

M9's bounds: a start past a plane by at most t crosses it at the start and restarts there 1e-12 m back, so the chord
after each plane starts at most δ + t off the folded line; the end image is exact, or for R and S off by the start's
own distance past the plane, which is under t. The point bound is npl (δ + t)/cos α, the angle's npl (δ + t)/L.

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

RED, M5 to M8. The relocation without a pass after the third plane (off a wedge the parcel ends lost there): every
E1, E2 and E4d leg ends with bc 0 and the warning's count 1, its record at the image after the third plane (1.5e-2 to
1.6e-1 m off the exit, alpha 0, Af 0), no IMPACT line, nothing booked; E4a to E4c end lost, not kept; E3's records
hold that image too (3.2e-3 to 1.5e-1 m off the fourth one); E4e and K3 pass. An exit after three planes counted a
loss after the pass: E1, E2 and E4d fail on the loss count, the record's code and the IMPACT line, E1 on M6, the
point and alpha pass. The limit lifted by one pass: E3a, c and d kept, E3b out through 301. The impact of such an
exit not booked: M6 alone, the cell's g and g-ero 0 (E1a: 2.4714 and 8.58e-4 expected). Such an exit counted lost as
well: the ten loss-count lines alone. Its impact velocity taken at the step's end: the impact velocity and g-ero of
every leg with drag (g-ero 0.25 to 0.60 % low), E1b without drag passing.

RED, M9. The walk before the clamp (from the face cell's centre): every leg's exit point 5.0e-3 to 2.1e-2 m off the
closed form (S3 0.71 m on its 15 m box), alpha 0.39° to 10°; M1 to M8 pass. The tolerance without its set-back term
(the band alone): C60 alone fails (7.7e-3 m off). Without its band term: S3 alone (0.71 m off). Not pinned by a leg:
the upper side of the tolerance (a thousand times t passes: no leg starts farther past a plane than t, and the chords
beside an edge that do, C2's and E1c's moved 3e-12 and 2e-11 m, end alike with either), nor the allowance above the
set-back (no leg's start lies past a plane by the set-back itself within its rounding).

Not seen here: a cell whose faces are not plane (the cell test holds a point that lies past both triangle planes of a
face only within its band, so a point can be held farther past the face's mean plane than t: a start there still
goes on from the face cell's centre); a chord beside the edge of two planes on the side where the walk takes the
plane it crosses second first (within 1e-9 of a cell's size of the edge), farther past the first
plane than t: lost with the warning (C2's chord moved 3e-12 and 2e-11 m, E1c's 3e-12 m); a chord aimed at the line
where a plane meets the wall within 2e-11 m, whose walk meets the plane and the wall in the other order than the
chord (it accepts a hit just beyond a face's border): the point, the angle and the speed right, the impact velocity's
component normal to the plane turned; a connection (101)
after three planes (the search after a mirror covers every block, so an image across a connection is found without a
walk); gas order 2; a 200 face that is not a wedge; thread counts (the case runs at 4 threads; `../step-wall` W6).

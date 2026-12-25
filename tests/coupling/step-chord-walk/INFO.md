# step-chord-walk

A time-accurate step whose chord crosses faces between two cells before the boundary face it leaves the domain
through, or before a connection, a periodic face or a symmetry plane; and the lookup of a stage state one or more
faces from the step-start cell, inside the domain or past a plane. At the end of the step the walk goes on from each
crossing of a face between two cells, set back into the next cell, with the chord's velocity and time interpolated
there; a stage state is looked up by the same walk from the step's start. `stepdrive impact` runs the step(s), then
`writeout` (the wall file), and prints per slot freed by an exit its exit code and cell, position and impact velocity;
the step log carries the books and the last stage's deposit per cell.

Decks (`tools/make_box_case.py`, built in `OUTPUT/`): x[0,0.15] y[0,0.05] z[0,0.05], 3 x 2 x 2 cells unless said, gas
at rest along y and z (2 m/s along x), every face not named an outlet (400):

- `plane`: y = 0 a symmetry plane (300), x = 0.15 a wall (301); `outlet`: the same with x = 0.15 an outlet;
- `corner200`: `plane` with z = 0 a plane and y = 0 a 200 face, the deck 1 m off the axis x so that the 200 face
  reflects (its normal is radial), not a wedge face;
- `periodic`: y = 0 and y = 0.05 a periodic pair (201), z = 0 a plane, x = 0.15 a wall;
- `conn`: two blocks of one cell along x joined by a connection (101), y = 0 a plane in both, x = 0.15 a wall;
- `stage`: `plane` with 4 cells along x, the gas at 2 m/s in the row y < 0.025 and 12 m/s above;
- `xrow`: 15 x 2 x 2 cells, the gas at 1 + 2.5 (i - 1) + 0.25 (i - 1)^2 m/s in column i (not linear: at gas order 2
  a dual cell other than the stage's gives another gas); `xrow3` the same with 3 cells along y.

Twins: each deck in one cell (no face between two cells; the `conn` legs run on `plane`'s). Phase file of
`step-wall-faces`, properties of `infrastructure/two-mat`, `[IGLOO-Erosion]` of `../step-wall` (Oka). Every start
lies off the cell centres and faces, so no crossing is a tie at gas order 2.

Legs, each named by the faces its chord crosses in order ("y face", "x face": a face between two cells):

- NoDrag, one step of 1e-3 s, gas orders 1 and 2. `plane`: W0 wall; W1 y face, wall; W2 x face, y face, wall; P0
  plane; P1 y face, plane; P2 plane, y face; P3 y face, plane, wall; P4 plane, y face, wall. `outlet`: U0 outlet; U1
  y face, outlet; U2 plane, outlet. `corner200`: N0 200; N1 y face, 200; N2 plane, 200, wall; N3 plane, 200.
  `periodic`: R0 periodic; R1 y face, periodic; R2 periodic, wall; R3 y face, periodic, wall; R4 plane, periodic,
  wall; R5 plane, periodic. `conn`: C0 101; C1 y face, 101; C2 101, wall; C3 101, y face, wall; C4 y face, 101,
  wall; C5 plane, 101, y face, outlet; C6 plane, 101.
- Stokes (d 3e-5), 3 stages, dt 2.5e-3 (dt/tau 0.31), `plane`, gas order 1: S0 wall; S1 y face, wall; S2 x face, y
  face, wall; S3 y face, plane, wall; S4 y face, plane; S5 no face.
- Stokes, 3 stages, dt 1e-3, `stage`: G1, its second stage state past the face y = 0.025 and the plane.
- Stokes, dt 1e-3, 2 and 3 stages, `xrow` and `xrow3`, gas orders 1 and 2: K1 to K4 from x = 0.0266 at 12, 22, 32
  and 42 m/s, the stage state x0 + dt v0 1, 2, 3 and 4 faces away; K5 from x = 0.1234 at -30 m/s, 3 faces back.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| M1 | NoDrag: per leg the exit code, position and impact velocity, or the end state; the census: no bc 0, no warning, every parcel accounted for | the straight line continued through faces between cells and connections, folded by the planes, wrapped by the periodic pair | 1e-10 m; 1e-12 of \|v\| (measured 9.4e-13 m, 2.2e-16) |
| M2 | NoDrag: `wall.tec` per wall cell, `g-A` and `g-ero` | M and M E (Oka) at M1's impacts over the step | 1e-12 relative (measured 7.0e-16) |
| M3 | NoDrag: two steps of dt/2 | one step of dt: the same outcome | 1e-10 m, 1e-12 of \|v\| (measured 9.4e-13 m) |
| M4 | the NoDrag legs at gas order 1; the Stokes legs in one step and in two | the twin on the one-cell deck | 1e-10 m, 1e-10 of \|v\| (measured 1.4e-17 m, 6.8e-12) |
| M5 | Stokes: every impact velocity | the exact relaxation at the exact crossing | twice the leading term of the chord's error, \|v0 - u_g\| h^2 θ(1 - θ)/2 \|u_gx/v0x\| (h = dt/tau, θ = t_c/dt; measured 0.46 to 0.48 of it) |
| M6 | `stage`: the end state, the books of P_x and P_y | the stage rows, each stage looked up at its mirror image (the gas of the image's row), its force mirrored back | 1e-12 m and of \|v\|; books 1e-9 of the start momentum (measured 5.2e-18 m, 2.5e-17, 1.6e-17) |
| M7 | Stokes: the parcels in flight after one step and after two of dt/2 | the 3-stage rows' local error less the two half steps', \|v0 - u_g\| 7 h^4/192 | twice it (measured 0.96 of it) |
| M8 | `xrow`, `xrow3`: the end state, the books of P_x, the last stage's deposit per cell (with 2 stages that of the far stage, with 3 the middle one) | the stage rows, each stage's gas that of the cell holding it (order 1) or interpolated between the two column centres around it (order 2), its force in that cell (order 1) or 1/8 of it in each of the eight cells around its dual cell (order 2) | 1e-12 m and of \|v\|; books 1e-9 of the start momentum; deposit 1e-9 of the largest (measured 1.4e-17 m, 1.8e-16, 8.5e-17, 4.3e-15) |

RED, the chord's start kept at the step's start in the end-of-step walk and in the stage lookup, and a parcel past a
periodic face that no cell of the partner block holds kept in flight (169 failures, ifx 2024.1): W1, W2, P1, P3, P4,
U1, N1, R1, R3, C2 to C5, S1 to S4 and G1 end with bc 0 and the warning; R2 and R4 stay in flight at x = 0.17 m, 0.02
m outside the domain, with no warning; `wall.tec` books half or none of the impacts. M8 fails every run whose far
stage lies two or more faces away (32 of 40; the one-face runs of K1 pass): the walk goes back and forth between the
start cell and its first neighbour and keeps the one the parity of its step count Nx + Ny + Nz + 2 gives, the first
neighbour on `xrow` and the start cell on `xrow3`, where the far stage reads its gas and puts its force (1.2 to 2.5
times the deposit off at order 1); at order 2 the dual-cell search reaches one cell around that cell and takes the
nearest dual cell (1.0 to 5.4 times off), so K3's third stage, two faces away, deposits in the right cells on `xrow`
and in the wrong ones on `xrow3`; the end velocities miss by 4e-3 to 7e-2 of |v| at order 1 and by 7e-5 to 6e-3 at
order 2 (with a gas linear along x, order 2 reads the right gas through the wrong dual cell). The chord going on from
a crossing with the step's start velocity and time: M4's twins 7.2e-2 and 3.9e-2 of |v|, M5 21 and 32 times the bound
(5 failures). The stage lookup without the walk past faces between cells: M6 2.0e-4 m and 5.0e-3 of |v|, books 3.5e-2
of the start momentum, and M8 as above (65 failures). The periodic branch keeping the parcel in flight: R2, R3 and R4
at x = 0.17 m (14 failures).

How often a run meets it: the step `next_step` offers bounds the parcels' rates (drag and heat), not their
displacement, so a step may carry a parcel across several cells. On `erosion/wall-flux`'s deck (15 x 5 x 5 cells of 1
cm, x = 0.15 a wall), 3000 parcels at 40 m/s up to 60° from x, NoDrag, one stage, stepped until every parcel left,
with q the displacement per step in cells: with the chord's start kept at the step's start, 124, 354 and 1134 parcels
end with bc 0 (4.1 %, 11.8 % and 37.8 % of the exits) at q = 0.1, 0.3 and 1, the parcels whose last chord, as a
straight line, leaves the domain from a cell other than the one it starts in (124, 354 and 1134), and the wall books
655, 620 and 508 of its 669 impacts; with the walk going on past faces between cells, 669 at the wall, 2331 at the
outlets and no bc 0 at every q (a scratch run, not part of the gate).

Not seen here: gas order 2 for the twins and the Stokes impacts (a one-cell deck has no interior dual cell); a walk
that crosses more than 2 (Nx + Ny + Nz) + 8 faces in one round (it ends with bc 0); a 103 or 104 wall; a periodic
face and then a plane whose image lies past another face, in one step (`../step-wrap-corner`); thread counts
(the case runs at 4 threads; `../step-wall` W6).

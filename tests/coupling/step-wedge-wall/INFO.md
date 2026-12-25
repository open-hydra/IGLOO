# step-wedge-wall

A step on an axisymmetric wedge whose end lies past a wall (300) off the axis plane. The mirror image about the
wall's facet keeps the end's azimuthal offset z while its radius shrinks, so it can lie outside the sector (by up to
2 pen tan(δ/2), pen the end's distance past the facet); the chord, followed through the faces in order, goes on from
the facet and turns by the sector at each k-plane it then crosses, so the end lies inside when the walk ends, the
population file written after the step holds it inside, and a restart through that file continues the run.

Deck: `INPUT` is `infrastructure/wedge-axis-row`'s (`make_fixture.py`: 20 × 8 cells, x in [0, 0.1], r up to 0.04,
a wedge of 1 degree with the k-planes at ∓δ/2, uniform gas u = 5 m/s, μ = 2e-5 Pa s; face 4, the outer facet
y_f = 0.04 cos(δ/2), is a wall 300), gas order 2, Stokes drag (τ = ρ_p d²/(18 μ) = 2.95 s), no heat. One parcel of
N = 1, d = 0.6 mm, in the outer cell row at x 0.03 + 0.137 dx, y 0.0365, z 1.2741e-4 (azimuth 0.2 δ), v (0.5, 0.4498,
0.022966) m/s: a step of 0.01 s ends 1.0e-3 m past the facet at azimuth 0.499 δ (one stage; 0.4986 δ at three).

Checks (`check.py`): F0 the closed form, independent of IGLOO: the step's rows (the Stokes rate in a uniform axial
gas, which no mirror and no turn changes), the image about y = y_f, that image turned back by nint(θ/δ) sectors; the
image lies outside the sector by 1.67e-5 m at one stage, 1.63e-5 m at three (the bound 2 pen tan(δ/2): 1.74e-5 and
1.73e-5 m): the leg reaches a mirror that leaves the sector. F1 `stepdrive run p 0.01 1` at one and three stages:
TAU is τ (1e-12 of it), the end state is the turned image (1e-12 m, 1e-12 m/s), its azimuth (−0.475 δ, −0.476 δ)
inside the sector. F2 one thread, three stages: 2 steps against 1 + 1 through the binary population (bytes).

F3, the corner cell (1, 8), whose faces x = 0 and y = y_f are both 300, at gas order 1 (at gas order 2 the parcel's dual
cell takes the x = 0 wall's mirror ghost, u = −5 m/s, and the gas it samples is not the uniform 5 m/s): a parcel from
(0.002, 0.039, 2.04205e-4) (azimuth 0.3 δ) at v (−0.202, 0.199848, 0.015287) m/s ends one step (one stage, dt 0.01)
1.0e-3 m past the facet and 2e-5 m past x = 0, at azimuth 0.499 δ. The relocation meets the facet first (at 0.50 of the
chord; x = 0 at 0.99); the image lies past x = 0, so no cell holds it and the chord goes on from the facet; that chord
meets the +δ/2 plane (at 0.80 of it) before x = 0 (0.98), where the rest of the chord turns by one sector, x still below
0; the turned chord goes on from the crossing in the same cell and meets x = 0 (at azimuth −0.458 δ, inside the face),
whose mirror puts the end in cell (1, 8): two mirror rounds and a turn. A turn is not one of the walk's mirror rounds:
the relocation takes three mirrors and, between two of them, at most ceiling(π/δ) + 1 k-planes (a straight chord sweeps
less than π); after the third mirror the walk goes on once more, an exit there recorded as any exit and an end in a cell
kept, and a fourth mirror or a chord past the bound ends the parcel lost (bc 0, counted in the step's warning); a stage
lookup takes two mirrors, the same number of k-planes between them and four passes through a connection or a periodic
face while its state lies past a k-plane, and past them the crossing point in the cell at the face. The end is the image
in both planes turned into the sector, (2.0e-5, 0.0389988, −3.2360e-4) m at −0.4754 δ with v (0.184366, −0.198874,
0.018709) m/s: one PARCEL line, no FREE line, the state against that closed form (1e-12 m, 1e-12 m/s), the slot in cell
(1,1,8,1) of the population file,
and 2 steps against 1 + 1 through it (bytes, one thread). At two and three stages (`run p 0.01 1`) stage 2 looks up the
state of stage 1, the one-stage end above: the facet's mirror, the turn at the +δ/2 plane and x = 0's mirror in one
lookup, two mirrors and a turn. A state past x = 0 takes the rate of its image there, whose gas is −5 m/s on the
parcel's side; the facet's mirror and the turns leave the Stokes rate unchanged. The ends, 6.82e-5 m and 1.16e-5 m from
x = 0 and 9.97e-4 m past the facet at azimuth 0.4987 δ, are mirrored at the facet and turned: one PARCEL line each, the
state against that closed form (1e-12 m, 1e-12 m/s); `check.py` prints the stage states.

F4, two chords that span cells (one stage, gas order 1), each past the facet and x = 0: a from (0.008, 0.03949975935,
1.378807309e-4) at (−0.802, 0.14987, 0.02056) m/s, the facet met in the start's column 2, its image (azimuth 0.5046 δ)
turned at the +δ/2 plane in column 1; b from (0.01428289239, 0.03898785668, −1.054754723e-4) at (−1.43923, 0.359228,
−0.0254266) m/s, the facet met in the start's column 3, its image (−0.5508 δ) turned at the −δ/2 plane in column 1.
After the turn the rest of the chord goes on from the crossing in column 1 and meets x = 0. One PARCEL line, no FREE
line, the end against the image in both planes turned into the sector (1e-12 m, 1e-12 m/s).

F5, exits through the outer wall on a step that crosses a sector plane: `standard/swirl-wedge`'s deck
(r up to 0.99 m, dx 0.01 m, faces 3 and 4 walls 301), no drag, gas order 1, `[IGLOO-Erosion]` Oka with
`erosion/wall-laws`'s constants for one material; `stepdrive impact 1 0.05 1` from x 0.5 + 0.137 dx. a from r 0.985 m
at azimuth 0.4 δ, meridian velocity (0, 0.12, 0.25) m/s: the chord crosses the +δ/2 plane (0.138 of it) before the
wall, which it meets at 0.818 in the next sector, at −0.008 δ turned by the sector (the start sector's facet plane,
outside that sector there, at 0.843); b from r 0.986 m at
0.44 δ, (0.1, 0.4, 0.06) m/s: the wall (0.200) before the plane (0.347), on the facet at 0.4747 δ in the start's
frame. The closed form is the chord turned alike at both ends into the frame of the sector it is in when it meets the
wall: the exit record bc 301 at that point (1e-12 m), alpha the chord's angle from the facet normal, 63.758994176° and
16.484497020° (1e-9 degree; the rounding of a chord of 0.014 to 0.021 m among coordinates of 1 m gives 1e-12 degree),
|u_p| = |v| (1e-12 of it); the IMPACT line's velocity, v turned into that frame (1e-12 m/s); `wall.tec`, one wall cell
hit, its g-ero / g-A the Oka ratio at that velocity, 2.846681367e-10 and 5.287909571e-10 (1e-12 of it).

F6, an exit through x = 0.1 (400) after the facet's mirror and a turn inside the relocation: a parcel from (0.0975,
0.0395, azimuth 0.2 δ) whose one-stage chord ends 3e-4 m past x = 0.1 and 3.5e-3 m past the facet at azimuth 0.49 δ;
the facet first (0.125 of the chord), its image at 0.584 δ; the chord from the facet meets the +δ/2 plane (0.773 of
it) before x = 0.1 (0.878). The closed form: that chord, from its start set back 1e-12 m from the facet to the image,
its crossing of x = 0.1 turned by the sector (azimuth −0.4617 δ): the exit record bc 400 at that point (1e-12 m), alpha
55.043787449° (1e-9 degree), |u_p| (1e-12 of it), the IMPACT line's velocity, that chord's velocity linear along it at
the crossing, turned (1e-12 m/s).

F7, relocations with several turns, a parcel from x 0.002 m beside the facet (azimuth 0.2 δ) whose one-stage chord ends
1e-5 m past x = 0 at azimuth 0.48 δ: a, v (−0.201, 2.29979, 0.0383267) m/s, the end 0.550 y_f past the facet, its
image at 1.653 δ: the facet's mirror, two turns, x = 0's mirror; b, (−0.201, 2.89976, 0.0433532) m/s, 0.700 y_f past
the facet, the image at 2.718 δ: the facet's mirror, three turns, x = 0's mirror. The closed form: the end mirrored
in both planes, turned into the sector by 2 and 3 sectors (1e-12 m, m/s).

F8, an exit through x = 0.1 after a mirror on a step whose end lies a sector over: from (0.0975, 0.0394995, azimuth 0.3
δ) at (0.28, 0.35, 0.06) m/s, the end at 1.075 δ; the chord meets the facet in the start's sector, then x = 0.1 from the
image. A leg of FO (below): the exit record bc 400 at (0.1, 0.03737976231, 9.01817878e-5), alpha 51.744298357° (the
1e-12 m set-back of the chord after the mirror moves it by 9e-9 degree, inside the closed form, which carries it), |u_p|
and the IMPACT line's velocity. Mirrored at the facet of the end's sector instead, alpha would be 51.425971°.

F9, a wall exit after a periodic wrap on a turned step: the deck with faces 1 and 2 a 201 pair (each record's payload
the partner cell and face) and face 4 301; from (0.0995, 0.0392990, azimuth 0.4 δ) at (0.3, 0.15, 0.04) m/s, the end
0.0025 m past x = 0.1 at 0.947 δ, turned by one sector: the chord crosses x = 0.1 at 0.167 of it and goes on from
x = 0, then meets the wall at 0.465 in the next sector. The closed form: that chord, past x = 0.1 moved by the period,
turned by the sector at the wall: the exit record bc 301 at (0.000894984, 0.0399984769, −2.3774452e-4) (1e-12 m),
alpha 63.508440099° (1e-9 degree), |u_p| (1e-12 of it), the IMPACT line's velocity (1e-12 m/s).

FO, the chord followed through the faces in order, 42 legs (`check.py` lists their starts) on seven decks: the deck
above (A, N 0.001 so that the offered step stays above 0.01 s near the axis), F5's without drag (S), L's (L), L's with
face 1 a 300 too (LM), A and L with their x faces a 201 pair (AP, its outer facet 301; LP) and L as two blocks joined by
a 101 face at x = 1 (L2, `make_wedge_case.py --blocks 2`). a: the facet met in the start's sector, the end a sector over
(A, L); b: a sector plane, then the facet, the end one or two sectors over (A, L); c: the same on the minus side; d:
passes near the axis over 17, 22, 150, 160 and 180 k-planes, two of them meeting the facet between, the last one below
the bound (A; d1 and d3 cross the sector planes in the axis row, whose faces pass through the row's nodes at r = 1e-8, z
= 0 and so lie inside the exact planes by up to 1e-8 sin(δ/2) = 8.7e-11 m: a start turned from one face lies outside the
other by twice that offset at its radius (7.0e-11 m at d1's first plane), and the walk enters the cell through that
face); e: two mirrors with a sector plane between (A); f: the a, b, c and e kinds and the near-axis passes at two and
three stages, whose stage lookups take the gas of the image found in face order (L, LM, A); g: exits after sector planes
and a mirror (A through x = 0.1, S through the outer wall 301 and x = 2); w1: a wrap through x = 0.1, four sector
planes, then the outer wall 301 (AP); n1: the 101 face, sector planes, then the facet, the end's x-y projection inside a
cell of block 2 (L2); fw2, fn2: the lookup of stage 2 wraps through x = 2 (LP) or passes the 101 face (L2) while its
state lies past sector planes; fm2: x = 0's mirror, sector planes, then the facet in the lookup of stage 2 (LM); m3:
three mirrors at the facet with planes between, then four planes (L); edge1: a start on a sector plane and a column face
at once, out through x = 2 (L). The closed form marches the straight chord in the base sector's frame: at a sector plane
the rest of the chord, both ends and both velocities, turned back by the sector; at a 300 face the end and its velocity
mirrored and the chord on from the crossing set back 1e-12 m; at a 201 face the chord moved by the period; at an exit
face the crossing, the velocity linear along the chord there, the chord's angle from the face normal. A stage's rate is
the Stokes slip in its cell's gas turned to the found state's azimuth, taken back through the lookup's mirrors and
turns. Checks: the kept end (1e-12 m, 1e-12 m/s), or the exit record's point (1e-12 m), alpha (1e-9 degree), |u_p|
(1e-12 of it), the IMPACT line's velocity (1e-12 m/s) and the face cell it books, the one the chord meets the face in.

L, a stage lookup that mirrors at a wall and then turns at a k-face. A deck built at test time:
`tools/make_wedge_case.py --nx 20 --nr 8 --lx 2.0` (U 1 m/s, solid-body swirl W = Ω y_c with Ω 0.2 s⁻¹, r in [0.19,
0.99], dx = dr = 0.1 m) with face 4 (the outer facet, 301) retagged 300; the phase file of `common`, the properties of
`standard/swirl-wedge` (τ = 2 s); gas order 1. One parcel at (0.97, 0.96, 5.026594e-3) (azimuth 0.3 δ), v (0.602,
0.799246, 0.071599) m/s, `run 2 0.05 1`. Its second stage's input (1.0001, 0.99996, 8.6065e-3) lies 1.0e-2 m past the
facet, inside the sector; the lookup's walk meets the facet (0.75 of its ray; x = 1 at 0.997, outside face 2's quad
there) and mirrors; the image (azimuth 0.503 δ, 1e-4 m past x = 1) lies outside the cell, and the ray from the facet's
crossing meets the +δ/2 plane (0.9445 of it) before x = 1 (0.9867), so the walk turns the image by one sector there and
finds it in cell (11, 8). L0 re-derives that order from the deck's geometry (a guard against a redesign of the leg); L1
the end state against the closed form (1e-12 m, 1e-12 m/s). At gas order 1 a stage takes its cell's value turned to the
azimuth of the state it looks up; both stages read row 8, (U, V, W) = (1, 0, Ω y_c(8)) with y_c(8) = 0.94 cos(δ/2), no
ghost enters. The stage rate of a state past the wall is then the mirrored rate of its image (a turn about the axis
leaves the Stokes rate in that gas unchanged, so it does not enter), and the end is mirrored at the facet and turned
into the sector.

X3, three mirrors at L's facet with sector planes between, then one more pass: deck L (x = 0 and x = 2 outlets, the
inner wall 301) and LX (L with x = 2 a wall 301 too, `[IGLOO-Erosion]` Oka); one parcel a run, one stage, dt 0.05,
Stokes (τ = 2 s), the FO marcher. E5, the outlet x = 2: a, the mirrors well inside the step; E5 itself, a start on the
facet; b a start on a sector plane; c the crossing on the line between rows 7 and 8; d the crossing on a sector plane,
compared in the frame of the copy recorded. E6, a wall: a x = 2 (LX); b the inner wall; c x = 2 between two rows (LX).
E7, a fourth mirror (c with x = 2 after it): one record bc 0 at the image the fourth mirror gives, the warning's count
1. K3w kept after three mirrors. Checks: the record's code, point (1e-12 m), alpha (1e-9 degree), Af and |u_p| (1e-12
relative), one IMPACT line, its face cell (either on the line between two) and velocity (1e-12 of |v|), no warning;
at a wall wall.tec's one cell hit, g-A and g-ero against M and M E over Af dt (1e-12 relative). Measured: points
3.3e-14 m, alpha 7.8e-13 degree, Af 3.3e-16, |u_p| 1.9e-15, impact velocities 4.1e-15, the masses 1.1e-14, the
fourth images 2.7e-15 m, K3w's end 5.7e-17 m and 3.6e-15 m/s: the marcher carries the walk's restarts 1e-12 m inside
each plane, so what is left is rounding.

RED, each defect planted in the code (a fresh build, the time-accurate wedge gates): the end folded into the sector
before its walk fails 43 claims here: the exits' angles 37.93° for 63.76° (F5 a) and 37.31° for 16.48° (F5 b) at the
outer wall, 51.43° for 51.74° at the outlet after a mirror (F8), 12.36° for 32.08° (g1) and g3 to g6 off by 0.3° to 40°;
F5's impact velocities 8.0e-4 and 1.4e-3 m/s off, F9's 1.4e-3 m/s, F8's 1.2e-2 m/s; 23 kept FO ends off by 4.4e-5 to
8.4e-3 m and 8.8e-3 to 5.9 m/s. A turn that walks on from the cell of the chord's start instead of the crossing's: F4 a
and F7 a lost, F2's restart refused, F9's exit off, eight FO legs lost and two exits recorded bc 0 (step-wedge and
step-wedge-spin fail too). The lookup's turned ray from the cell centre instead of the turned crossing: fb2's end
velocity 8.4e-5 m/s off. A turn after a mirror merged into the turn before it (its map back then crosses the mirror):
fb2 and fdw2 at two stages, fb3 and fdw3 at three, 1.5e-2 to 3.7e-2 m/s off. The turn bound two short, ceiling(π/δ) − 1:
d6's pass over 180 planes ends lost; one short keeps it (a straight chord crosses at most 180 planes of 1 degree, the
bound's last unit is a margin no chord reaches). The impact booked in the face cell before the chord's: the six FO exits
fail on the booked cell. An error stop in the closing fold whenever it turns: every time-accurate wedge gate stays green
(the fold turns nothing in them). The connection search before the walk run also when the end lies past a k-plane: w1
and n1 lost (bc 0). A lookup's ray from the face centre after a mirror: fm2's end velocity 2.5e-4 m/s off. No pass
through a connection or a periodic face while the lookup's state lies past a k-plane: fn2 8.7e-5 and fw2 6.3e-5 m/s off.
No fourth pass after three mirrors: m3 lost. On X3, the relocation that counts an exit after three mirrors a loss:
E5 and E6 end with bc 0 and the warning's count 1, no IMPACT line, E6's wall.tec empty (the record's point, alpha
and Af are the crossing's); the limit lifted by one pass: E7a and E7b kept, E7c out through 400; the impact of such an
exit not booked: E6's wall.tec alone; such an exit counted lost as well: the eight loss-count lines alone; its impact
velocity taken at the step's end: every exit's impact velocity, E6's g-ero 0.31 to 0.85 % low.

What it cannot see: a wall whose facet is not normal to y. The near-axis lookups on A (fd, fdw) tell the facets apart
only through x = 0's mirror and the parcel being kept: the gas there is axial, which a turn leaves unchanged; the L and
LM legs, whose gas swirls, are the ones that do. Nor: the lookup's turn at gas order 2 beside a 300 facet (the symmetry
ring's even fit of the ghosts has no closed form here: L runs at gas order 1); the corner parcel F3 kept at gas order 2
(there its dual cell takes the x = 0 wall's mirror ghost and is a quarter of the cell: F3 runs at gas order 1); more
than two mirrors in one lookup, a periodic face or a connection after three mirrors in one relocation, a lookup past
four connection or periodic passes, a 103 connection (the 101 branch's), the fold after the walk on a walk that ended
lost (no leg ends one), a chord past the bound (a straight chord crosses at most 180 k-planes of 1 degree: the bound's
last unit is a margin no leg reaches).
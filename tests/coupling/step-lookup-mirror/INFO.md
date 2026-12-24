# step-lookup-mirror

The stage lookup of a time-accurate step whose stage state lies past a symmetry plane: the lookup follows the
straight ray from the step-start position to the stage state through the faces in the order the ray meets them; at
the plane the state and its velocity are mirrored about it and the ray goes on from its crossing towards the mirrored
state; an outlet or a wall met then gives the boundary cell and the crossing point there. The stage's gas, and the
force it deposits, are those of that cell (at gas order 2, interpolated at that point). `stepdrive impact` runs one
step of one parcel and prints its IMPACT or PARCEL line, the gas's books and the last stage's deposit per cell (SRC).

Decks (`tools/make_box_case.py --no-inlet --ny 2 --nz 2 --ug 2` with the options of `legs.json`, built in
`OUTPUT/`): x[0,0.15] y[0,0.05] z[0,0.05], every face an outlet (400) but those a deck names.

- `row-out`, `row-wall`: 4 x 2 x 2 cells, y = 0 a plane (300), x = 0.15 an outlet or a wall (301); the gas velocity
  along x 2 m/s in the row y < 0.025, 12 m/s above. `corner-out`, `corner-wall`: the same with z = 0 a plane too.
- `col-out`, `col-wall`: 15 x 2 x 2 cells, z = 0 a plane, y = 0.05 an outlet or a wall (301); the gas velocity
  along x 1 + 2.5 (i - 1) + 0.25 (i - 1)^2 m/s in column i. The wall is on y = 0.05 and the gas varies along x: at
  gas order 2 the ghosts of a 301 face set the gas velocity normal to it to zero, so a wall on x = 0.15 under a gas
  u(y) would read 0 at any crossing point.

Stokes drag, no heat, material A of `../step-wall-faces` (2950 kg/m^3), d 3e-5 m, N 1000, T 600 K; dt/tau 0.153 (2
stages) and 0.305 (3 stages). Every start, crossing, image and end lies at least 5e-4 m from any edge, cell face
and plane of cell centres it is not on, the stage states at least 1e-4 m.

| leg | deck | gas order | stages | what stage 2's lookup meets |
| :--- | :--- | ---: | ---: | :--- |
| L1 | row-out | 1 | 2 | the plane y = 0, then the outlet x = 0.15 in the other gas row's boundary cell |
| L2 | row-wall | 1 | 2 | the plane y = 0, then the wall x = 0.15 in the other gas row |
| L3 | row-wall | 1 | 3 | a face between cells, the plane y = 0, then the wall x = 0.15 |
| L4 | col-out | 1 | 3 | the plane z = 0, then the outlet y = 0.05 in another gas column; the parcel stays in flight |
| L5 | col-wall | 1 | 3 | a face between cells, the plane z = 0, then the wall y = 0.05; in flight |
| L6 | col-out | 2 | 2 | the plane z = 0, then the outlet y = 0.05 in one boundary cell, at another crossing point; in flight |
| L7 | col-wall | 2 | 2 | the plane z = 0, then the wall y = 0.05 in one boundary cell; the parcel ends on the wall |
| L8 | col-wall | 2 | 3 | the plane z = 0, then the wall y = 0.05 in one boundary cell; in flight |
| L9 | corner-out | 1 | 2 | the plane y = 0, then the outlet x = 0.15 before the plane z = 0 |
| L10 | corner-wall | 1 | 2 | the planes y = 0 and z = 0, then the wall x = 0.15 in the other gas row |
| L11 | corner-out | 1 | 3 | the planes y = 0 and z = 0, then the outlet y = 0.05, parallel to the first plane |
| G1 | corner-wall | 1 | 3 | two perpendicular planes, the mirrored state inside the domain: the same for any restart point on a plane |

The expected values in `legs.json` (17 digits) come from an independent oracle of the rule: the chord against the
boundary facets, nearest first, without a cell walk, and the stage rows with each stage's gas that of the cell or
point the lookup gives (checked against `../step-chord-walk`'s stage oracles and a third time in unfolded
coordinates at 50 digits).

| gate | quantity | tolerance |
| :--- | :--- | :--- |
| per leg | the outcome line: IMPACT (exit code and face cell) or PARCEL (in flight) | exact |
| per leg | position | IMPACT 1e-10 m, PARCEL 1e-12 m |
| per leg | velocity | PARCEL 1e-12 of \|v\|; IMPACT 1e-12 of \|v\| + \|dv\| minDist / L (N_r + the mirror term) (below) |
| per leg | the gas's momentum books | 1e-9 of the parcel's start momentum M \|v0\| |
| per leg | the last stage's deposit summed over the cells (gas order 1: in the cell `legs.json` names alone) | 1e-9 of its largest momentum component |

With 2 stages the end position does not depend on stage 2's gas: the velocity, the books and the deposit see the
lookup.

An IMPACT velocity is the step's velocity at the crossing, linear in the chord fraction. The walk goes on past a face
between two cells from minDist (1e-12 m) ahead of the crossing, past a plane from minDist off it along the normal,
both with the crossing's velocity. Past a face between cells the shortfall s becomes, at the next event (fraction t),
(1 - t) (s + minDist / L) / (1 - tau - minDist / L), tau the crossing's fraction and L the chord: after N_r such faces
s <= N_r minDist / L while consecutive events lie more than minDist apart, s = 0 at the step's end. A plane's set-back
is a shortfall minDist \|n_p . n_e\| / (L \|d . n_e\|) at an exit face of normal n_e met in direction d, carried
through later mirrors. The limit is 1e-12 \|v\| + \|dv\| minDist / L (N_r + that factor summed over every plane the
step crosses), \|dv\|, L, the planes and the exit face from the oracle's step (`legs.json`, `step`), N_r counted from
the last mirror to the impact; a leg with consecutive events within minDist is refused.

RED, the ray on from the centre of the plane's face cell instead of the crossing: L1-L10 fail on the velocity
(2.7e-3 to 2.2e-2 of \|v\|), the books (2.7e-3 to 7.2e-2 of M \|v0\|) and the deposit, L3, L4, L5 and L8 on the
position too (4.4e-4 to 1.2e-3 m); G1 passes. L11 passes there too: it pins the limit's mirror term, not the lookup
(with the term out of the limit it fails on the correct lookup at 2.028 of the limit); L1 to L10 separate the two
restarts.

Not seen here: a plane met within about 1e-11 m of a cell edge; a lookup past a connection or a periodic face and then
another boundary; three or more planes; faces that are not planar; a wedge (`../step-wedge-wall`).

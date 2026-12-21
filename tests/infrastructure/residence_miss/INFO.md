# INFO — residence_miss (the residence estimate of a ray that meets no face)

`computeDeltat` (`src/lib/obj_particles.f90`) estimates a segment's time in a cell: the distance along the velocity
from the checkpoint to the exit face of the cell (`computeDs`, ray against the faces' triangles) over the speed. A
parcel that lies on the face it leaves through, grazes out of the face it lies on, or lies past a face moving away,
sends a ray that meets no face: the only face ahead is at distance 0 (rejected), every other one behind or parallel.
A hexahedron then takes its span, the largest distance between two of its vertices (`cellSpan`,
`src/lib/geometry.f90`; a box: its body diagonal). A quadrilateral (a 2D dual cell at the second gas order) keeps
eps over the speed, which `ord2Deltat` replaces by the residence from the point moved inside its tolerance band.

The box has edges (2⁻⁶, 2⁻⁷, 2⁻⁵) m at (0.25, 0.5, 0.125) m, every coordinate exact, the speed 4 m/s: the span is
|(2⁻⁶, 2⁻⁷, 2⁻⁵)| = 0.0358 m.

## Tests (`test_residence_miss.f90`, ctest `test_residence_miss`, labels `unit;infrastructure;geometry`)

| id | compared | status |
|---|---|---|
| M1 | on the +x face, moving along +x: a miss, span/|v| = 8.95e-3 s to 1e-14 | PASS |
| M2 | on the +y face, moving along +x and out of the face by 2⁻²⁰ of the speed (the +x face met 2⁻²⁷ m past the cell): a miss, span/|v| to 1e-14 | PASS |
| M3 | 2⁻¹⁰ m past the +z face, moving away along +z: a miss, span/|v| to 1e-14 | PASS |
| H1 | inside, moving along (4, 2, 1): a hit, the exit face's distance in closed form over the speed, to 1e-12 | PASS |
| H2 | on the edge through the −x, −y, −z corner, moving along it: a hit at the +x face's corner, 2⁻⁶ m over the speed, to 1e-12 | PASS |
| Z | at rest: 1e-3 s exactly | PASS |
| Q | a quadrilateral, on its +x edge moving along +x: a miss, eps/|v| = 2.5e-9 s | PASS |

## RED

On the estimate before the span (the ray's miss value), M1-M3 fail and the rest pass: M1 and M2 take 1 m over the
speed (0.25 s, 28 times the span's), M3 the distance back to the last face tried, the +z face's plane (2⁻¹⁰ m:
2.44e-4 s).

## Why a unit test

The miss fires in the suite where a parcel sits on the face it leaves through (database streams injected on a node
plane, children born on the outlet plane, a parcel grazing a symmetry plane's dual face): it leaves on its first
step, and the estimate only sets where the refinement onto the face starts. With the ray's miss value, streams in a
uniform gas at its speed (10, 1e-3 and 1e-6 m/s) injected on a node plane exit 7e-9 after the transit time,
relative, as streams injected inside a cell do: the exit time does not see the miss value.

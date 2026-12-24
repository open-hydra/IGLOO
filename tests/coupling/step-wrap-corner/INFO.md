# step-wrap-corner

A time-accurate step whose chord passes a periodic face (201) and a symmetry plane (300) whose mirror image lies past
another face of the corner, on a box that is neither an axisymmetric wedge nor a planar slab. At the end of the step
the walk from the step-start cell transports the end state through the periodic face and goes on from the partner
face; at the plane it takes the end state's mirror image. When that image lies past the other face of the corner, a
second round starts from the chord's crossing of the plane, the chord taken as the walk took it: past the periodic
face, on the partner's side, where the plane met lies. `stepdrive impact` runs one step and prints each parcel in
flight (`PARCEL`), each slot freed (`FREE`) and each exit (`IMPACT`); the population file holds each slot's cell.

Decks (`tools/make_box_case.py`, built in `OUTPUT/`): x[0,0.15] y[0,0.05] z[0,0.05], 3 x 3 x 3 cells, the gas at 2 m/s
along x; y = 0 and y = 0.05 a periodic pair (201), x = 0.15 a symmetry plane (300), x = 0 and z = 0 outlets (400);
z = 0.05 a second symmetry plane (`corner`) or an outlet (`corner-out`). Phase file of `step-wall-faces`, properties of
`infrastructure/two-mat`. Every start and every end in flight lies at least 5e-4 m off the faces and the planes through
the cell centres, and no crossing passes within 5e-4 m of a cell edge, so no step is a tie at either gas order.

Legs, one parcel each, NoDrag, one stage, one step of 1e-3 s, named by the boundary faces the chord crosses in order:

- `corner`: Y1 periodic, plane x (the image at x = 0.15 inside the domain: one round); Y2 periodic, plane x, plane z
  (the image past z = 0.05: the second round after the wrap); Y3 plane x, periodic, plane z (the wrap and the second
  plane in the second round); Y4 periodic y = 0, plane x, plane z (Y2 through the other face of the pair).
- `corner-out`: Y5 periodic, plane x, outlet z and Y6 periodic y = 0, plane x, outlet z (the second round after the
  wrap ends at the outlet); Y7 plane x, periodic, outlet z (the wrap in the second round).

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| G0 | each leg's chord as a straight line: its boundary crossings in the order its label names, within the step; the margins off cell edges, faces and centre planes | the line's crossings with every grid plane | 5e-4 m |
| M1 | `corner`, gas orders 1 and 2, 1 and 4 threads: per leg the end state; the population file's slot cell; one `PARCEL` line per leg, no `FREE` or `IMPACT` line, no exit record, no `no cell holds` warning | the straight line x0 + v0 dt translated by the period along y and mirrored at x = 0.15 and z = 0.05, position and velocity; the cell that holds it | 1e-12 m; 1e-12 of \|v\| (rounding of a translation and two mirrors of coordinates below 0.2 m; measured 1.4e-17 m, 1.4e-16) |
| M2 | `corner-out`, the same runs: per leg one `IMPACT` line, its exit code, face cell, position and velocity; one `FREE` line and one exit record (400) per leg, no `PARCEL` line, no warning | the straight line wrapped by the period and mirrored at x = 0.15, at its crossing of z = 0.05: code 400, the face cell that holds it | 1e-10 m (the second round's chord starts 1e-12 m off the plane; `../step-chord-walk`'s tolerance); 1e-12 of \|v\| (measured 8.3e-13 m, 1.4e-16) |

RED, the chord of a wrapped walk passed to the second round without the walk's periodic transport (16 failures, ifx
2024.1): the second round starts from the chord's crossing of the plane on the other side of the periodic pair, 1.3e-2
m outside the box (y = 0.0628 for Y5, -0.0128 for Y6), no crossing is found on its chord and the exit keeps the end
state: Y5 and Y6 exit at the mirror image itself, (0.1387, 0.0201, 0.0547) and (0.1387, 0.0299, 0.0547), 4.7e-3 m past
the outlet and 9.4e-3 m off the crossing, in the face cell (3, 2) for (3, 1) and (3, 3), at both gas orders and thread
counts. Y1 to Y4 and Y7 pass: past a second plane the end state is the image of the image, which the chord does not
change (the walk from the misplaced start still reaches the plane z = 0.05), and Y7's wrap happens inside the second
round's walk.

Not seen here: drag (the chord's velocity interpolated at the plane after a wrap: `../step-chord-walk` without a
wrap); more than two boundary faces after the wrap; a connection (101) or a 200 face before the corner; several steps;
a plane whose normal has a component along the period (there the transport moves the chord's crossing of the plane
along the chord too).

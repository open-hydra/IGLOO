# db-gas-interp

At gas order 2 a database stream without a velocity (none of `up`, `vp`, `wp`) and without `temp0` takes the gas
velocity and temperature interpolated at its injection point in its dual cell, the sample the integration takes there
(trilinear; bilinear on a one-layer deck). On a face, an edge or a node of the dual cells the interpolation is the
same in every dual cell holding the point, so the value does not depend on which one the face rule takes.

## Setup

The case's own run is a control on `sym-plane-skate`'s `INPUT/` (linked: `drag-stokes`'s box, uniform gas 10 m/s
along x and 600 K, no inlet): four streams, first rows at 10, 0, 0 m/s and 600 K. `check.py` writes three decks with
`tools/make_box_case.py --no-inlet` and sets their cell values of u, v, w and T linear in the cell centre
(u = 10 + 200 x + 40 y + 30 z, v = 1 + 20 x - 30 y + 10 z, w = -0.5 + 10 x + 20 y - 40 z, 0 on a one-layer deck,
T = 600 + 1000 x + 500 y + 300 z):

| leg | deck | streams |
|---|---|---|
| BOX | 60 x 5 x 5 | inside a dual cell; on a dual face (x on a cell centre); on a dual edge (x, y); on a node |
| BOXQ | BOX's deck, u += 4000 x² + 3000 y² + 2000 z², T += 20000 x² + 10000 y² + 8000 z² in the cells | BOX's streams; the expected state is the trilinear interpolation of the eight cell values around the point, which a neighbouring dual cell's extrapolation misses (a linear field it reproduces) |
| P2D | 60 x 5 x 1 | inside; on a y face; on a node: placed at rest in the lower dual cell (equal centre distances) |
| P2G | the same, rows 0.8 times the one below | on the y face through row 3's centre and on the node there: placed at rest in the upper dual cell (the closer centre) |
| P2T | P2D's deck | P2D's face point twice, `up = 0`, `wp = 0`, `vp = +0.5` and `-0.5`, no `temp0`: placed in the upper and the lower dual cell by the velocity |

## Checks

I1: each stream's first trajectory row holds u, v, w and T equal to the field at its point (one-layer decks: x, y and
the centres' z; P2T: u, v, w the given velocity) within the F12.6 half-ULP plus 1e-9 relative. I0: the control's
first rows at 10, 0, 0 m/s and 600 K.

## RED

An injection at the first node of the dual cell (`dbInjectionFallback` reading `gas(:,1)` with the nodes given): every
inside, face and edge stream off by at least 0.12 m/s in u (P2T: in T only) and 0.77 K whichever dual cell holds it,
up to 1.2 m/s and 10.5 K; a node stream only if the search does not return the dual cell whose first node is the node
itself (the upper one along every axis). Measured: 11 of the 15 lines fail, the four I0 lines pass; u off by
0.263 to 1.2 m/s and T by 2.125 to 10.5 K (P2T: T by 5.775 K), the node streams included (the search returns a
dual cell whose first node is not the node).

The interpolation taken in the next dual cell along i (node values and nodes alike): BOX passes (a linear field is
extrapolated exactly), BOXQ fails on its four streams (u 0.0345 to 0.05 m/s and T 0.1725 to 0.25 K off), the
one-layer legs fail too.

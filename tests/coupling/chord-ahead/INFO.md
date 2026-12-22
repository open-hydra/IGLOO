# chord-ahead

`chordAhead` (`src/lib/IGLOO_Mod_Inject.f90`), the chord ℓ of the release rule's residence time τ = ℓ/|v|: from a
point along a unit direction, the largest distance to a face of the hexahedron met ahead. On a mesh of one cell layer
(a planar slab) the two k-faces are skipped and the ray runs along the in-plane part of the direction, the distance
returned along the direction to the plane of the lateral face it meets. Unit test `test_chord_ahead`, every value to
1e-13 relative against its closed form, on the injection decks' cell (0.0375 × 0.025 × 0.025 m, point (1e-8, 0.0125,
0.0125)):

| Check | Cell, direction | ℓ [m] |
|---|---|---|
| C1 | box, along x | 0.0375 − 1e-8 = 3.749999e-02 |
| C2 | box, (cos 0.3, sin 0.3, 0) | (0.0375 − 1e-8)/cos 0.3 = 3.925317459016e-02 (the i face) |
| C3 | box, (cos 0.6, sin 0.6, 0) | 0.0125/sin 0.6 = 2.213790245860e-02 (the j face) |
| C4 | sheared x' = x + 0.5 y, (cos 0.2, sin 0.2, 0) | (0.0375 − 1e-8)/(cos 0.2 − 0.5 sin 0.2) = 4.257821190554e-02 |
| C5 | one layer 0.05 m thick, point z 0.025, (cos 0.8, 0, sin 0.8) | slab: (0.0375 − 1e-8)/cos 0.8 = 5.382464313447e-02; six faces: 0.025/sin 0.8 = 3.485019548472e-02 |
| C6 | one layer, along x | 0.0375 − 1e-8, slab or not |
| C7 | a point behind the cell, looking away | no face met (the caller then takes the cell's span) |

RED: the slab rule dropped fails C5's slab value (the k face, 3.485e-02); a chord taken as the nearest face's (min in
place of max) passes these convex cells, and so does every rule that returns the exit face of a convex cell.

Not seen: a warped face (its two triangles), a point outside its cell (the release's point is pinned inside).

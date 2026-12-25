# step-inj-wedge

The release train of 403 sites on an axisymmetric wedge inlet. The sites, their points, rates and pending mass are
the steady pinning's per face cell: the points lie in the meridian plane (|z| up to 4.4e-19 m, the round-off of
a face centre summed from nodes at ±z), a site's rate is gp times its face cell's area, the trapezoid
(r_(j+1)² − r_j²) sin(δ/2) cos(δ/2) of the sector. The chord of the residence time follows
the slab rule on a mesh of one cell layer: the two k-faces are ignored, the direction is the release velocity's part
in the meridian plane.

Deck: `tools/make_wedge_case.py --nx 5 --nr 4 --lx 0.05 --omega 0 --u0 1` (built in `OUTPUT/`; 5 x 4 cells of
0.01 x 0.2 m, gas at 1 m/s along x), its face-1 cells 403 (gp 0.5 kg/s/m², kV 1, Tp 350 K, radius 5.945e-6 m);
NoDrag, NoHeat, parcels-per-cell 3, dt 1e-4, 1000 steps, one thread. Areas 1.0122e-3, 1.7103e-3, 2.4084e-3,
3.1065e-3 m².

| Leg | release direction | τ_res [s] | site 1: first, every [steps] | releases per site | M of site 1 [kg] |
|---|---|---|---|---|---|
| W1 | (1, 0, 0) | 9.99999e-3 | 26, 25 | 39 | 1.265299466703e-06 |
| W2 | (cos 0.8, 0, sin 0.8) | 1.435322764348e-2 | 37, 36 | 27 | 1.822031232052e-06 |

Checks: P the notice and the points (|z| ≤ 1e-15 m, x = 1e-8); T1 the release record against
`tools/inj_tools.release_train` (lx 0.05): clock, site, ID, M (1e-12), the site's points, the velocity (1e-12 m/s);
T2 at every step INJ mass + pending = the sites' rate times the time (1e-12), INJ momentum = (U, 0, W) times the
mass (the meridian frame: the releases lie at θ below 1e-18 rad); T3 the exit record's IDs.

RED, each defect planted in the code: a chord that meets the k-faces (the six-face rule on the wedge) ends
the residence time on a k-plane, 3.5e-3 to 1.1e-2 s by site in W2: other release steps (T1: 112 releases, 108
expected).

What it cannot see: the release of a site with several points (one per face cell here), a 401 site (its gas mass
flow comes from a parent).

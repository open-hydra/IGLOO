# step-wedge-spin

Shared steps that sweep tens of sectors: the turn into the sector takes as many sectors as the state swept, in one
rotation, at every stage lookup and at every step end. Deck: `standard/swirl-wedge`'s (see `step-wedge`), gas order 2,
Stokes drag (τ = 2 s), no heat. One parcel of N = 1, d = 0.6 mm, at (0.105 + 0.137 dx, 0.2 + 0.0685 dr, 0) with
v (0.05, 0, 2): 10 rad/s about the axis at the start. With dt = 0.06 s it sweeps 30, 19, 11, 6 and 4 sectors in its
five steps (the replica), and spirals out to r ≈ 0.59.

Checks: R `stepdrive run 3 0.06 5` against `tools/wedge_tools.replica` (x, v to 1e-12; STEP and BOOK to 1e-12 of
M|v0|), the end azimuth in the sector; O the error at t = 0.3 s against the exact motion, ratios 2, 4, 8 at 1, 2, 3
stages (dt 0.06, 0.03, 0.015); D one step of two stages: stage 2's input lies 31 sectors away, its x-y projection in
the start cell; the source loads the geometry cells (11, 2), (11, 3), (12, 2), (12, 3) of the dual cell of the turned
state, not (11, 1), (11, 2), (12, 1), (12, 2), those of the projection; it sums to the replica's deposit.

RED, each defect planted in the code: without the turn at the start of the lookup (the state's projection
inside the start cell is taken as it is) the source lands in the projection's cells (D), the parcel ends 3.1e-6 m off
(R) and the ratios at 2 and 3 stages leave their windows (O); a mirror in place of the turn fails R and D and takes
the ratios at 2 and 3 stages out of their windows (O); an end-of-step turn of the position alone moves the parcel by
0.27 m (R); none leaves it at 1.225 rad (R).

What it cannot see: heat (NoHeat).

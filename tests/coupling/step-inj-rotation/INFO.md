# step-inj-rotation

A site with P > 1 pinned points releases its k-th parcel (k from 0) at point `1 + mod(k, P)`, and its points are
those the steady pinning makes on the same deck, in the same order. Deck J of step-inj-train with `[IGLOO-BC] ds =
1.0` (cm): the `ds`-based pinning puts several points in each 25 x 25 mm face cell (P read from stepdrive's SITE
lines, not predicted). N = 3, dt = 1e-4, 400 steps: 39 releases a site, the times and masses of step-inj-train B (P3:
a site's rate is the face cell's, not the points').

P4 runs the same deck steady (`IGLOO_EXE`, `time-accurate = false`): the injection record's rows in ID order are the
pinning order; each is one site's point (1e-12 m), and the points of each site come in that site's order.

RED: on a build without the release there is no release (P1-P3). Every release at the site's first point fails P2 at
the second release; a
rate per point (P times the cell's) fails P3; a pinning of its own in the time-accurate set-up that drops `ds` fails
P1 (one point a site) and P4; a site that keeps its points in another order fails P4.

Not seen: points that `fsample` or a per-cell ds column (bc.txt field 9) place (the same pinning routine).

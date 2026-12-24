#!/usr/bin/env python3
"""plane-200-offaxis: a 200 face of a mesh that is not an axisymmetric wedge reflects (a symmetry plane), whatever
the azimuth of its normal about the x axis.

Deck A of tests/coupling/step-deck-a (a 3-D box x [0, 0.15], y [0, 0.05], z [0, 0.05], 60 x 5 x 5 cells, gas at rest
at 600 K) with every face an outlet (400) but the z-max face, 200 (make_fixture.py). Two DB parcels of 1 mm
(tau = 9.1 s, Stokes; heat at Tp = Tg) from (0.0123, y0, 0.0251) with v (1, 0, 0.3): a straight line (the drag is
along the velocity in a gas at rest) to the plane z = 0.05 at x = 0.0953, mirrored there, to the outlet x = 0.15 at
z = 0.1 - 0.0251 - 0.3 (0.15 - 0.0123) = 0.03359. P1 at y0 = 0.0412 meets the face cell of centre y 0.045, whose
outward normal (0, 0, 1) has the azimuth y_c / (y_c^2 + z^2)^(1/2) = 0.669 about the x axis (above 0.5: the face test
of a wedge takes it for a sector plane); P2 at y0 = 0.0151, centre y 0.015, azimuth 0.287 (a plane either way).
  1. no give-up line in the log;
  2. two exits, each at x = 0.15, y = y0 and z = 0.03359 to 5e-7 m (half the last decimal of the exit record's F12.6);
  3. the premise: P1's face azimuth above 0.5, P2's below.
"""
import math
import sys

OUTLOC = "OUTPUT/outloc-A.dat"
LOG = "run_out.txt"
X0, Z0, U, W, LX, LZ = 0.0123, 0.0251, 1.0, 0.3, 0.15, 0.05
Y0 = {1: 0.0412, 2: 0.0151}
TOL = 5.0e-7   # the exit record prints F12.6: half its last decimal
GIVE_UP = ("no net progress", "stuck in cell", "Inner loop", "outer maxIter", "non-finite state", "marking gone")


def main():
    fails = []
    try:
        log = open(LOG).read()
    except FileNotFoundError:
        print("[FAIL] %s not found -- did the solver run?" % LOG)
        return 1
    for g in GIVE_UP:
        if g in log:
            fails.append("the log carries %r" % g)
    zx = 2.0 * LZ - Z0 - W / U * (LX - X0)
    xh = X0 + (LZ - Z0) * U / W
    az = {}
    for pid, y in Y0.items():
        yc = (math.floor(y / 0.01) + 0.5) * 0.01
        az[pid] = yc / math.hypot(yc, LZ)
    print("closed form: the plane met at x %.6f, the exit at z %.8f; face azimuths %s" % (xh, zx, az))
    if not (az[1] > 0.5 > az[2]):
        fails.append("the premise: face azimuths %r, the case needs P1's above 0.5 and P2's below" % az)
    exits = {}
    try:
        for ln in open(OUTLOC).read().splitlines()[2:]:
            c = ln.split()
            if len(c) == 11:
                exits[int(float(c[8]))] = [float(q) for q in c[0:3]]
    except FileNotFoundError:
        print("[FAIL] %s not found" % OUTLOC)
        return 1
    if sorted(exits) != [1, 2]:
        fails.append("exit IDs %r, expected [1, 2]" % sorted(exits))
    for pid, p in sorted(exits.items()):
        want = [LX, Y0.get(pid, float("nan")), zx]
        err = max(abs(a - b) for a, b in zip(p, want))
        print("ID %d: exit %r, expected %r (%.1e)" % (pid, p, want, err))
        if not (err <= TOL):
            fails.append("ID %d: exit %r, expected %r (> %.0e)" % (pid, p, want, TOL))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        return 1
    print("[PASS] plane-200-offaxis: a 200 face of a box reflects, whatever its normal's azimuth about the axis")
    return 0


if __name__ == "__main__":
    sys.exit(main())

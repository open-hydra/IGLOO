#!/usr/bin/env python3
"""
inlet-delta-u0 -- a 411 inlet in a gas at rest: the speed ratio 1 without a march, counted once per sweep.

A 2x2x2 box, the gas at rest, four inlet cells coded 411 (delta = 1.0e-3 m), one parcel per cell.

Gates
  U1  the run log carries, once, the sweep's line
      " [IGLOO] 4 parcel(s) of a 411/413 inlet given the speed ratio 1, no march over delta: the reference gas speed
      (411: of the face, 413: of the injection cell) is 0 or not finite"
  U2  the setup line "[IGLOO] injection length delta (codes 411/413) on 4 inlet cells" once
  U3  four trajectories, each first row at u = v = w = 0 (the gas speed times the ratio), x = 0
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COUNT = (" [IGLOO] 4 parcel(s) of a 411/413 inlet given the speed ratio 1, no march over delta: the reference gas"
         " speed (411: of the face, 413: of the injection cell) is 0 or not finite")
SETUP = "[IGLOO] injection length delta (codes 411/413) on 4 inlet cells"


def fail(msg):
    print("[FAIL] " + msg)
    return 1


def main():
    rc = 0
    log = open(os.path.join(HERE, "run_out.txt"), errors="replace").read()
    n = log.splitlines().count(COUNT)
    if n != 1:
        rc |= fail(f"U1 the ratio-1 count line appears {n} time(s) (expected 1): {COUNT!r}")
    else:
        print("U1 the run log counts the 4 parcels given the speed ratio 1 once PASS")
    n = log.count(SETUP)
    if n != 1:
        rc |= fail(f"U2 the setup line appears {n} time(s) (expected 1)")
    else:
        print("U2 the setup line counts the 4 cells of code 411 once PASS")
    first, cur = [], None
    for ln in open(os.path.join(HERE, "OUTPUT", "trajectories-A.dat")):
        if ln.startswith("ZONE"):
            cur = "new"
        elif cur == "new" and ln.strip():
            first.append([float(t) for t in ln.split()[:6]])
            cur = None
    bad = [r for r in first if r[0] != 0.0 or any(abs(v) != 0.0 for v in r[3:6])]
    if len(first) != 4 or bad:
        rc |= fail(f"U3 {len(first)} trajectories (expected 4), {len(bad)} first row(s) off x = 0, u = v = w = 0")
    else:
        print("U3 four parcels start at x = 0 with u = v = w = 0 PASS")
    print("[PASS] inlet-delta-u0" if rc == 0 else "[FAIL] inlet-delta-u0")
    return rc


if __name__ == "__main__":
    sys.exit(main())

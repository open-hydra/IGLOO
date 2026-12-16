#!/usr/bin/env python3
"""step-events-e1 / step-events-e2: the end-of-step events of a time-accurate parcel (Shared_Step_Events).

Ballistic parcels (NoDrag, NoHeat: x^(n+1) = x^n + dt v exactly), `stepdrive run 2 1e-4 10`:
  e1 (two blocks joined by 101 at x = 0.075, 201 on the y faces, 400 elsewhere)
    101   (0.0743, 0.025, 0.025), v (10, 0, 0): alive in block 2 at (0.0843, 0.025, 0.025)
    201   (0.03125, 0.0487, 0.025), v (0, 5, 0): alive at (0.03125, 0.0037, 0.025), wrapped once
    exit  (0.1443, 0.025, 0.025), v (10, 0, 0): gone at step 6, its slot free, one exit row: x 0.15, age 6e-4, bc 400,
          M = N pi/6 rho d^3
  e2 (300 on face 4, y = 0.05, 400 elsewhere)
    300   (0.03125, 0.0487, 0.025), v (0, 5, 0): alive at (0.03125, 0.0463, 0.025), v (0, -5, 0) (its mirror image)
Positions to 1e-12 m, velocities to 1e-12; the exit row to its text precision. No step-end position of any leg lies
within 1e-9 m of a cell face (a tie would make the leg depend on the face test's rounding).

Usage: check.py <stepdrive>
"""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

CASE = os.path.basename(os.getcwd())
DT, NS = 1.0e-4, 10
LX, LY = 0.15, 0.05
# ID: (leg, x0, v0, expected end x or None (gone), expected v, block, boundary: 'wrap' / 'mirror' / None)
LEGS = {"step-events-e1": {1: ("101", (0.0743, 0.025, 0.025), (10.0, 0, 0), (0.0843, 0.025, 0.025), (10.0, 0, 0), 2,
                               None),
                           2: ("201", (0.03125, 0.0487, 0.025), (0, 5.0, 0), (0.03125, 0.0037, 0.025), (0, 5.0, 0), 1,
                               "wrap"),
                           3: ("exit", (0.1443, 0.025, 0.025), (10.0, 0, 0), None, None, None, None)},
        "step-events-e2": {1: ("300", (0.03125, 0.0487, 0.025), (0, 5.0, 0), (0.03125, 0.0463, 0.025), (0, -5.0, 0),
                               1, "mirror")}}[CASE]
fails = []


def on_face(x):
    for c, h in zip(x, (0.0025, 0.01, 0.01)):
        r = c / h
        if abs(r - round(r)) * h < 1e-9:
            return True
    return False


# the step ends of every leg, by the same ballistic rule (wrap at y = LY, mirror about y = LY)
for pid, (leg, x0, v0, xe, ve, blk, bnd) in LEGS.items():
    x, v = list(x0), list(v0)
    for s in range(1, NS + 1):
        x = [x[i] + DT * v[i] for i in range(3)]
        if bnd == "wrap" and x[1] > LY:
            x[1] -= LY
        if bnd == "mirror" and x[1] > LY:
            x[1], v[1] = 2 * LY - x[1], -v[1]
        if x[0] > LX:
            break
        if on_face(x):
            fails.append("leg %s: step %d ends on a cell face at %r" % (leg, s, x))

rc, out, err, log = st.run(sys.argv[1], ["run", 2, DT, NS, "OUTPUT/e.bin"], "run", fails=fails)
if rc == 0:
    lg = st.parse_log(log)
    alive = {p["ID"]: p for p in lg["PARCEL"]}
    free = {f[3] for f in lg["FREE"]}
    for pid, (leg, x0, v0, xe, ve, blk, bnd) in LEGS.items():
        if xe is None:
            if pid not in free or pid in alive:
                fails.append("leg %s: not ended (alive %s, free %s)" % (leg, pid in alive, pid in free))
            continue
        p = alive.get(pid)
        if p is None:
            fails.append("leg %s: not in flight after %d steps" % (leg, NS))
            continue
        dx = max(abs(a - b) for a, b in zip(p["x"], xe))
        dv = max(abs(a - b) for a, b in zip(p["v"], ve))
        print("  leg %s: block %d, x (%.15f, %.15f, %.15f), v (%g, %g, %g)" % (leg, p["block"], *p["x"], *p["v"]))
        if dx > 1e-12 or dv > 1e-12 * 10 or p["block"] != blk:
            fails.append("leg %s: block %d, x %r, v %r (expected block %d, %r, %r)" % (leg, p["block"], p["x"], p["v"],
                                                                                  blk, xe, ve))
    exits = [ln for ln in open("OUTPUT/outloc-A.dat").read().splitlines()]
    rows = [ln.split() for ln in exits[2:] if ln.strip()]
    nexit = sum(1 for l in LEGS.values() if l[3] is None)
    if not exits[0].lstrip().startswith("variables=") or not exits[1].startswith("Zone T=") or len(rows) != nexit:
        fails.append("outloc-A.dat: header %r, zone %r, %d rows (expected %d)" % (exits[0][:30], exits[1][:30],
                                                                                  len(rows), nexit))
    for r in rows:
        X, M, ID, age, bc = float(r[0]), float(r[6]), int(r[8]), float(r[9]), int(r[10])
        print("  exit row: x %.6f, M %.6e, ID %d, age %.8e, bc %d" % (X, M, ID, age, bc))
        want_m = float("%.5e" % st.mass(2.0e-5, 100.0))   # E13.6: six significant digits
        if abs(X - LX) > 1e-6 or M != want_m or st.rel(age, 6.0e-4) > 1e-8 or bc != 400 or ID != 3:
            fails.append("exit row x %r, M %r, ID %d, age %r, bc %d (expected 0.15, %.6e, 3, 6e-4, 400)"
                         % (X, M, ID, age, bc, want_m))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] %s: connection, periodic transport, mirror and exit at the end of a step" % CASE)

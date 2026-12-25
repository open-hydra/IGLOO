#!/usr/bin/env python3
"""step-wedge-spin: shared steps that sweep tens of sectors, on tests/standard/swirl-wedge's frozen gas (gas order 2,
Stokes drag, tau = 2 s, no heat). One parcel of N = 1 (d 0.6 mm) at (0.105 + 0.137 dx, 0.2 + 0.0685 dr, 0) with
v (0.05, 0, 2): 10 rad/s about the axis at the start, it spirals outward through 30 sectors in the first step of
0.06 s.
  R  `stepdrive run 3 0.06 5`: the parcel's x and v against tools/wedge_tools.replica to 1e-12 (x over 1 m, v over
     1 m/s); STEP's momentum and BOOK against the replica's at every step to 1e-12 of M |v0|; the end azimuth in the
     sector; the replica's largest fold 25 sectors or more
  O  `stepdrive run p dt N`, (dt, N) = (0.06, 5), (0.03, 10), (0.015, 20): the error of y, z, v, w at t = 0.3 s
     against the exact motion (modulo whole sectors), ratios in [1.9, 2.1], [3.8, 4.2], [7.6, 8.4] for p = 1, 2, 3
  D  `stepdrive run 2 0.06 1`: stage 2's input lies 31 sectors away; its source loads the geometry cells of the dual
     cell of that state turned into the sector ((11, 2), (11, 3), (12, 2), (12, 3)), not those of its x-y projection
     ((11, 1), (11, 2), (12, 1), (12, 2)); the sum is the replica's deposit (1e-12 of its norm)
Usage: check.py <stepdrive>"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import wedge_tools as wt  # noqa: E402

D = wt.DELTA
PARCEL = [([0.105 + 0.137 * wt.DX, 0.2 + 0.137 * wt.DR * 0.5, 0.0], [0.05, 0.0, 2.0], 1.0)]
RUNS = ((0.06, 5), (0.03, 10), (0.015, 20))
WIN = {1: (1.9, 2.1), 2: (3.8, 4.2), 3: (7.6, 8.4)}
TOL = 1e-12
PSCALE = wt.M1 * math.sqrt(0.05 ** 2 + 2.0 ** 2)

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")


def run_leg(p, dt, n):
    dd = wt.write_leg(os.path.join(OUT, "p%d-n%d" % (p, n)), "one spinning parcel, %d stages" % p, PARCEL,
                      deck=os.path.join(HERE, "INPUT"))
    rc, out, err, log = wt.leg(drv, dd, ["run", p, dt, n, "OUTPUT/end.bin"], "run", fails=fails)
    if rc != 0:
        return None
    lg = wt.parse_log(log, "p=%d N=%d" % (p, n), fails)
    if len(lg["PARCEL"]) != 1 or len(lg["STEP"]) != n:
        fails.append("p=%d N=%d: %d parcels, %d steps logged, expected 1 and %d" % (p, n, len(lg["PARCEL"]),
                                                                                    len(lg["STEP"]), n))
        return None
    return lg


# R
lg = run_leg(3, 0.06, 5)
if lg is not None:
    rep = wt.replica(PARCEL, 3, 0.06, 5)
    r = lg["PARCEL"][0]
    ex = max(abs(a - b) for a, b in zip(r["x"], rep["x"][0]))
    ev = max(abs(a - b) for a, b in zip(r["v"], rep["v"][0]))
    eP = max(max(abs(a - b) for a, b in zip(row[3:6], st_[1])) for (s, row), st_ in zip(lg["STEP"], rep["steps"]))
    eG = max(max(abs(a - b) for a, b in zip(bk[0:3], st_[2][0:3])) for bk, st_ in zip(lg["BOOK"], rep["steps"]))
    th = abs(wt.theta(r["x"]))
    print("  R: against the replica x %.1e m, v %.1e m/s; STEP %.1e, BOOK %.1e of M|v0|; end |theta| %.3e; folds per "
          "step %s" % (ex, ev, eP / PSCALE, eG / PSCALE, th, rep["folds"]))
    if not (max(ex, ev) <= TOL):
        fails.append("R: the parcel differs from the replica by x %.3e m, v %.3e m/s (> %.0e)" % (ex, ev, TOL))
    if not (eP <= TOL * PSCALE and eG <= TOL * PSCALE):
        fails.append("R: STEP %.3e, BOOK %.3e of M|v0| from the replica (> %.0e)" % (eP / PSCALE, eG / PSCALE, TOL))
    if not (th <= 0.5 * D * (1.0 + 1e-9)):
        fails.append("R: the end azimuth %.6e lies outside the sector" % th)
    if max(rep["folds"]) < 25:
        fails.append("R: the replica's largest fold is %d sectors (the case needs 25)" % max(rep["folds"]))

# O
for p in (1, 2, 3):
    e = []
    for dt, n in RUNS:
        g = lg if (p, dt, n) == (3, 0.06, 5) else run_leg(p, dt, n)
        if g is None:
            break
        r = g["PARCEL"][0]
        xe, ve = wt.exact(PARCEL[0][0], PARCEL[0][1], dt * n)
        k = round((wt.theta(xe) - wt.theta(r["x"])) / D)
        xr, vr = wt.rot(r["x"], k * D), wt.rot(r["v"], k * D)
        e.append(max(abs(xr[1] - xe[1]), abs(xr[2] - xe[2]), abs(vr[1] - ve[1]), abs(vr[2] - ve[2])))
    if len(e) != len(RUNS):
        continue
    q = [e[0] / e[1], e[1] / e[2]] if min(e) > 0.0 else [0.0, 0.0]
    print("  O p=%d: errors %s, ratios %.3f %.3f" % (p, " ".join("%.3e" % a for a in e), q[0], q[1]))
    if not all(WIN[p][0] <= a <= WIN[p][1] for a in q):
        fails.append("O p=%d: ratios %.4f %.4f outside [%.1f, %.1f]" % (p, q[0], q[1], *WIN[p]))

# D
ONE = PARCEL
dd = wt.write_leg(os.path.join(OUT, "deposit"), "one spinning parcel, one step", ONE, deck=os.path.join(HERE, "INPUT"))
rc, out, err, log = wt.leg(drv, dd, ["run", 2, 0.06, 1, "OUTPUT/end.bin"], "run", fails=fails)
if rc == 0:
    rep = wt.replica(ONE, 2, 0.06, 1)
    x, v = rep["last"][0]
    xf, vf, n = wt.fold(x, v)
    want = set((1, i, j, 1) for i, j in wt.geo_cells(*wt.dual_cell(xf[0], xf[1])))
    proj = set((1, i, j, 1) for i, j in wt.geo_cells(*wt.dual_cell(x[0], x[1])))
    src = {c: q for c, q in wt.parse_log(log, "D", fails)["SRC"]}
    have = set(c for c, q in src.items() if any(abs(a) > 0.0 for a in q))
    tot = [sum(q[i] for q in src.values()) for i in range(4)]
    eD = max(abs(a - b) for a, b in zip(tot, rep["lastdep"])) / max(abs(q) for q in rep["lastdep"])
    print("  D: stage 2's input %d sectors away; cells %s (the projection's %s); sum against the deposit %.1e" % (
        n, sorted(have), sorted(proj), eD))
    if have != want:
        fails.append("D: cells loaded %s, expected %s" % (sorted(have), sorted(want)))
    if want == proj:
        fails.append("D: the case does not tell the turned state's cells from the projection's (%s)" % sorted(want))
    if not (eD <= TOL):
        fails.append("D: the source sums to %r, the replica's deposit %r" % (tot, rep["lastdep"]))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-wedge-spin: steps sweeping tens of sectors: the rows with the fold, order, the deposit's cells")

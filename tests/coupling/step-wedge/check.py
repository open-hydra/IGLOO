#!/usr/bin/env python3
"""step-wedge: the shared step on an axisymmetric wedge, on tests/standard/swirl-wedge's frozen gas (the annular wedge
of tools/make_wedge_case.py: 1 degree, x in [0, 2], r in [0.19, 0.99], 200 x 40 cells; U = 1, V = 0, W = OMEGA y_c with
OMEGA = 0.2 rad/s), gas order 2, Stokes drag (tau = 2 s), no heat. Three parcels of N = 1 (d 0.6 mm) at
x0 = 0.105 + 0.137 dx, off the dual-node lines: P1 at r 0.5 + 0.137 dr, theta 0, v (0.9, 0, 0.1); P2 there with
v (0.9, 0.05, 0); P3 at r 0.3 + 0.137 dr, theta 0.3 delta, v (0.9, 0, 0.12) turned with it.
  R  `stepdrive run p 0.05 20` for p = 1, 2, 3: each parcel's x and v against tools/wedge_tools.replica (the rows, each
     stage on the gas at its state, each step's end turned back into the sector by as many sectors as it swept,
     position and momentum) to 1e-12 (x over 1 m, v over 1 m/s); STEP's momentum (meridian frame) and BOOK (the gas's
     books of meridian deposits) against the replica's at every step to 1e-12 of M |v0|
  B-axial      the axial momentum of parcels + gas (STEP + BOOK) conserved at every step to 1e-12 of M |v0|
  B-energy     the energy of parcels + gas conserved at every step to 1e-12 of E0
  B-radial     the radial momentum of parcels + gas drifts, in the meridian frame, by the exact motion's inertial
               integral int sum M w^2/r dt (wedge_tools.inertial) at t = 1 s, within 2 (2^p/(2^p - 1)) |D(0.05) -
               D(0.025)| + 1e-12 of M |v0|, D the replica's drift at that step (the Richardson estimate of the drift's
               step error at order p, from the oracle: a defect of the run cannot widen it)
  B-azimuthal  the azimuthal momentum likewise, against int -sum M v_r w/r dt
  B-angular    the angular momentum about the axis (ANG: the parcels' sum (x X P)_x, the gas's sum r_c q_theta of
               its cells over the same rows) closes at every step to the replica's error of that quadratic invariant
               under the rows, within the replica's bound sum b_k dt M |a_theta| dr_k of a deposit placed in its dual
               cell's geometry cells rather than at the parcel's radius (dr_k the largest distance from the parcel's
               radius to their centres) + 1e-12 of M |v0| m
  S  every parcel's end azimuth in the sector, |theta| <= delta/2 (1 + 1e-9); the replica turns P1 and P3 by 10 sectors or
     more over the run (P2, without azimuthal velocity at the start, 2 times)
  D  the last stage's source: summed over the cells, the replica's last deposit (1e-12 of its norm); non-zero only in
     the geometry cells of the parcels' dual cells (the last stage's input turned into the sector)
  O  `stepdrive run p dt N`, (dt, N) = (0.05, 20), (0.025, 40), (0.0125, 80): the error of y, z, v, w at t = 1 s
     against the exact motion (wedge_tools.exact, modulo whole sectors), ratios in [1.9, 2.1], [3.8, 4.2], [7.6, 8.4]
     for p = 1, 2, 3
Usage: check.py <stepdrive>"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import wedge_tools as wt  # noqa: E402

D = wt.DELTA
X0 = 0.105 + 0.137 * wt.DX
RA, RB = 0.5 + 0.137 * wt.DR, 0.3 + 0.137 * wt.DR
PARCELS = [([X0, RA, 0.0], [0.9, 0.0, 0.1], 1.0),
           ([X0, RA, 0.0], [0.9, 0.05, 0.0], 1.0),
           ([X0, RB * math.cos(0.3 * D), RB * math.sin(0.3 * D)], wt.rot([0.9, 0.0, 0.12], 0.3 * D), 1.0)]
RUNS = ((0.05, 20), (0.025, 40), (0.0125, 80))
WIN = {1: (1.9, 2.1), 2: (3.8, 4.2), 3: (7.6, 8.4)}
TOL = 1e-12

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
PSCALE = wt.M1 * math.sqrt(0.9 ** 2 + 0.1 ** 2)


CACHE = {}


def run_leg(p, dt, n):
    if (p, n) in CACHE:
        return CACHE[(p, n)]
    CACHE[(p, n)] = None
    dd = wt.write_leg(os.path.join(OUT, "p%d-n%d" % (p, n)), "three parcels, %d stages" % p, PARCELS,
                      deck=os.path.join(HERE, "INPUT"))
    tag = "run"
    rc, out, err, log = wt.leg(drv, dd, ["run", p, dt, n, "OUTPUT/end.bin"], tag, fails=fails)
    if rc != 0:
        return None
    lg = wt.parse_log(log, tag, fails)
    par = sorted(lg["PARCEL"], key=lambda r: r["ID"])
    if len(par) != len(PARCELS):
        fails.append("p=%d N=%d: %d parcels logged, expected %d" % (p, n, len(par), len(PARCELS)))
        return None
    CACHE[(p, n)] = (lg, par)
    return lg, par


# R, B, S, D
for p in (1, 2, 3):
    got = run_leg(p, 0.05, 20)
    if got is None:
        continue
    lg, par = got
    rep = wt.replica(PARCELS, p, 0.05, 20)
    ex = max(abs(a - b) for r, x in zip(par, rep["x"]) for a, b in zip(r["x"], x))
    ev = max(abs(a - b) for r, v in zip(par, rep["v"]) for a, b in zip(r["v"], v))
    print("  R p=%d: parcels against the replica: x %.1e m, v %.1e m/s" % (p, ex, ev))
    if not (max(ex, ev) <= TOL):
        fails.append("R p=%d: the parcels differ from the replica by x %.3e m, v %.3e m/s (> %.0e)" % (p, ex, ev, TOL))
    if len(lg["STEP"]) != 20 or len(lg["BOOK"]) != 20:
        fails.append("R p=%d: %d STEP and %d BOOK lines, expected 20" % (p, len(lg["STEP"]), len(lg["BOOK"])))
        continue
    E0 = lg["START"][1][5]
    eP = eG = eX = eE = eL = 0.0
    if 0 not in lg["ANG"] or len(lg["ANG"]) != 21:
        fails.append("B-angular p=%d: %d ANG lines, expected 21 (START and every step)" % (p, len(lg["ANG"])))
    for (s, row), book, (t, pm, G, E, L, GL, BD) in zip(lg["STEP"], lg["BOOK"], rep["steps"]):
        eP = max(eP, max(abs(a - b) for a, b in zip(row[3:6], pm)) / PSCALE)
        eG = max(eG, max(abs(a - b) for a, b in zip(book[0:3], G[0:3])) / PSCALE)
        eX = max(eX, abs(row[3] + book[0] - lg["START"][1][2]) / PSCALE)
        eE = max(eE, abs(row[6] + book[3] - E0) / abs(E0))
        if s in lg["ANG"] and 0 in lg["ANG"]:
            dL = lg["ANG"][s][0] + lg["ANG"][s][1] - lg["ANG"][0][0] - (L + GL - rep["L0"])
            eL = max(eL, abs(dL) / (BD + TOL * PSCALE))
    print("  R p=%d: STEP momentum %.1e, BOOK momentum %.1e of M|v0|; B-axial %.1e, B-energy %.1e; B-angular at "
          "%.2f of its bound" % (p, eP, eG, eX, eE, eL))
    if not (eP <= TOL and eG <= TOL):
        fails.append("R p=%d: STEP momentum %.3e, BOOK momentum %.3e of M|v0| from the replica (> %.0e)" % (p, eP, eG,
                                                                                                         TOL))
    if not (eX <= TOL):
        fails.append("B-axial p=%d: parcels + gas move the axial momentum by %.3e of M|v0| (> %.0e)" % (p, eX, TOL))
    if not (eE <= TOL):
        fails.append("B-energy p=%d: parcels + gas move the energy by %.3e of E0 (> %.0e)" % (p, eE, TOL))
    if not (eL <= 1.0):
        fails.append("B-angular p=%d: the angular momentum about the axis closes at %.3f of its bound (> 1)" % (p, eL))
    th = [abs(wt.theta(r["x"])) for r in par]
    nf = [sum(rep["folds"][k * len(PARCELS) + ip] for k in range(20)) for ip in range(len(PARCELS))]
    print("  S p=%d: end |theta| %s (half sector %.6e); replica folds %s" % (p, " ".join("%.3e" % q for q in th),
                                                                            0.5 * D, nf))
    if not all(q <= 0.5 * D * (1.0 + 1e-9) for q in th):
        fails.append("S p=%d: an end azimuth %s lies outside the sector" % (p, th))
    if min(nf[0], nf[2]) < 10:
        fails.append("S p=%d: the replica folds P1 and P3 only %d and %d times (the case needs 10)" % (p, nf[0], nf[2]))
    src = {c: q for c, q in lg["SRC"]}
    tot = [sum(q[i] for q in src.values()) for i in range(4)]
    dn = max(abs(q) for q in rep["lastdep"])
    eD = max(abs(a - b) for a, b in zip(tot, rep["lastdep"])) / dn
    want = set()
    for x, v in rep["last"]:
        xf, vf, n = wt.fold(x, v)
        want |= set((1, i, j, 1) for i, j in wt.geo_cells(*wt.dual_cell(xf[0], xf[1])))
    have = set(c for c, q in src.items() if any(abs(a) > 0.0 for a in q))
    print("  D p=%d: source sum against the last deposit %.1e of its norm; %d cells loaded, %d expected" % (
        p, eD, len(have), len(want)))
    if not (eD <= TOL):
        fails.append("D p=%d: the source sums to %r, the replica's last deposit %r" % (p, tot, rep["lastdep"]))
    if have != want:
        fails.append("D p=%d: cells loaded %s, expected %s" % (p, sorted(have), sorted(want)))


# O: the order against the exact motion
def terr(x, v, xe, ve):
    k = round((wt.theta(xe) - wt.theta(x)) / D)
    xr, vr = wt.rot(x, k * D), wt.rot(v, k * D)
    return max(abs(xr[1] - xe[1]), abs(xr[2] - xe[2]), abs(vr[1] - ve[1]), abs(vr[2] - ve[2]))


for p in (1, 2, 3):
    errs = []
    for dt, n in RUNS:
        got = run_leg(p, dt, n)
        if got is None:
            break
        errs.append([terr(r["x"], r["v"], *wt.exact(x0, v0, dt * n)) for r, (x0, v0, N) in zip(got[1], PARCELS)])
    if len(errs) != len(RUNS):
        continue
    for ip in range(len(PARCELS)):
        e = [errs[k][ip] for k in range(len(RUNS))]
        q = [e[0] / e[1], e[1] / e[2]] if min(e) > 0.0 else [0.0, 0.0]
        print("  O p=%d parcel %d: errors %s, ratios %.3f %.3f" % (p, ip + 1, " ".join("%.3e" % a for a in e), q[0],
                                                                  q[1]))
        if not all(WIN[p][0] <= a <= WIN[p][1] for a in q):
            fails.append("O p=%d parcel %d: ratios %.4f %.4f outside [%.1f, %.1f]" % (p, ip + 1, q[0], q[1], *WIN[p]))

# B-radial, B-azimuthal: the meridian-frame drifts against the inertial integrals
INER = wt.inertial(PARCELS, 1.0)
for p in (1, 2, 3):
    a = CACHE.get((p, 20))
    if a is None:
        continue
    row, book, p0 = a[0]["STEP"][-1][1], a[0]["BOOK"][-1], a[0]["START"][1]
    drift = [row[4 + i] + book[1 + i] - p0[3 + i] for i in range(2)]
    pm0 = [sum(N * wt.M1 * wt.to_meridian(v0, x0)[i] for x0, v0, N in PARCELS) for i in range(3)]
    rd = []
    for dt, n in ((0.05, 20), (0.025, 40)):
        t, pm, G = wt.replica(PARCELS, p, dt, n)["steps"][-1][0:3]
        rd.append([pm[1 + i] + G[1 + i] - pm0[1 + i] for i in range(2)])
    fac = 2.0 * 2 ** p / (2 ** p - 1.0)
    for i, (name, tag) in enumerate((("radial", "B-radial"), ("azimuthal", "B-azimuthal"))):
        tol = fac * abs(rd[0][i] - rd[1][i]) + TOL * PSCALE
        err = abs(drift[i] - INER[i])
        print("  %s p=%d: %s drift %.10e, inertial integral %.10e: off by %.2e, tolerance %.2e" % (
            tag, p, name, drift[i], INER[i], err, tol))
        if not (err <= tol):
            fails.append("%s p=%d: the %s drift %.10e differs from the inertial integral %.10e by %.3e (> %.3e)" % (
                tag, p, name, drift[i], INER[i], err, tol))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-wedge: the shared step on a wedge: the rows with the sector fold, meridian books, deposits, order")

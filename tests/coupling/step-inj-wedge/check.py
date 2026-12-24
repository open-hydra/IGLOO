#!/usr/bin/env python3
"""step-inj-wedge: the release train of 403 sites on an axisymmetric wedge inlet against the release rule's closed form.

Deck: tools/make_wedge_case.py --nx 5 --nr 4 --lx 0.05 --omega 0 --u0 1 (a wedge of 1 degree, x in [0, 0.05],
r in [0.19, 0.99], 5 x 4 cells, gas at 1 m/s along x); its face-1 cells 403 (gp 0.5 kg/s/m^2, kV 1, Tp 350 K, radius
5.945e-6 m, Dirac): a site's rate gp A_j, A_j = (r_(j+1)^2 - r_j^2) sin(delta/2) cos(delta/2), the trapezoid of the
sector's face. NoDrag, NoHeat, parcels-per-cell 3, `stepdrive run 3 1e-4 1000`, one thread.
  P  the setup notice: 4 sites, its points those of the POINT lines, parcels-per-cell 3; every POINT at |z| <= 1e-15
     m and x = 1e-8 (the steady pinning's points, in the meridian plane up to the face centre's round-off: the sum of
     four nodes at +-z gives |z| up to 4.4e-19 m on this deck)
  W1 release direction the inward normal (1, 0, 0): tau_res = (0.01 - 1e-8)/1: every 25 steps from step 26, 39
     releases per site; W2 (alpha 0, beta 0.8): (cos 0.8, 0, sin 0.8), the chord in the meridian plane (the k-planes
     ignored): tau_res = (0.01 - 1e-8)/cos 0.8, every 36 steps from step 37, 27 per site
     (tools/inj_tools.release_train, lx 0.05)
  T1 the release record's rows (injection-A.bin) = release_train's releases: count, clock, site, ID; X Y Z = the
     site's POINTs in turn, bit for bit; M to 1e-12 relative; U V W = the release velocity (1e-12 m/s)
  T2 at every step: INJ mass + pending = (sum of the site rates) x (sum of dt) to 1e-12 relative; INJ momentum =
     (U, 0, W) x mass to 1e-12 of it
  T3 the exit record (outloc-A.bin) = release_train's exits (count and IDs)
Usage: check.py <stepdrive>"""
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "..", "tools")
sys.path.insert(0, TOOLS)
import inj_tools as it  # noqa: E402
import wedge_tools as wt  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
D = wt.DELTA
GP, NX, NR, LXW = 0.5, 5, 4, 0.05
DRW = (wt.R1 - wt.R0) / NR
AREA = [((wt.R0 + (j + 1) * DRW) ** 2 - (wt.R0 + j * DRW) ** 2) * math.sin(0.5 * D) * math.cos(0.5 * D)
        for j in range(NR)]
DT, NSTEP = 1.0e-4, 1000


def deck(name, beta):
    """The deck of a leg, None (and a FAIL line) when make_wedge_case.py fails."""
    path = os.path.join(OUT, name)
    os.makedirs(path, exist_ok=True)
    gen = subprocess.run([sys.executable, os.path.join(TOOLS, "make_wedge_case.py"), path, "--nx", str(NX), "--nr",
                          str(NR), "--lx", str(LXW), "--omega", "0", "--u0", "1"], stdout=subprocess.DEVNULL,
                         stderr=subprocess.PIPE, universal_newlines=True)
    if gen.returncode != 0:
        fails.append("%s: make_wedge_case.py exits %d: %s" % (name, gen.returncode, gen.stderr.strip()[-300:]))
        return None
    wt.inlet403(path, "   5.00000E-01   1.00000E+00   0.00000E+00   %.5E   3.50000E+02   5.94500E-06   0.00000E+00"
                      "   Dirac   0.00000E+00" % beta)
    for f, src in (("phase.txt", os.path.join(HERE, "..", "..", "common", "phase.txt")),
                   ("properties.dat", os.path.join(HERE, "..", "..", "standard", "swirl-wedge", "INPUT",
                                                   "properties.dat"))):
        if not os.path.lexists(os.path.join(path, f)):
            os.symlink(os.path.abspath(src), os.path.join(path, f))
    return path


for tag, beta, first, gap, per in (("W1", 0.0, 26, 25, 39), ("W2", 0.8, 37, 36, 27)):
    vel = [math.cos(beta), 0.0, math.sin(beta)]
    dk = deck("deck-" + tag, beta)
    if dk is None:
        continue
    dd = it.write_case(os.path.join(OUT, tag), dk, "403 sites on a wedge, beta %.1f" % beta)
    rc, out, err, log = it.leg(drv, dd, ["run", 3, repr(DT), NSTEP, "OUTPUT/end.bin"], tag, threads=1, fails=fails)
    if rc != 0:
        continue
    note = it.notice(out)
    d = it.parse(log)
    pts = [d["POINT"].get((1, 1, s + 1), []) for s in range(NR)]
    npt = sum(len(p) for p in pts)
    print("  P %s: notice %s; points per site %s" % (tag, note, [len(p) for p in pts]))
    if note != (NR, npt, 3):
        fails.append("P %s: the setup notice %s, expected (%d sites, %d points, N 3)" % (tag, note, NR, npt))
    if min(len(p) for p in pts) == 0 or any(abs(q[2]) > 1e-15 or abs(q[0] - it.EPS_PIN) > 1e-15
                                            for p in pts for q in p):
        fails.append("P %s: the points %r are not all at |z| <= 1e-15 m, x = %.0e" % (tag, pts, it.EPS_PIN))
        continue
    want, wext = it.release_train(NX, list(range(NR)), 3, [DT] * NSTEP, [GP * a for a in AREA], v=vel[0], lx=LXW)
    got = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
    s0 = [w["step"] for w in want if w["site"] == 0]
    print("  %s: %d releases, %d expected (site 1 from step %d every %d: %d)" % (tag, len(got), len(want), s0[0],
                                                                              s0[1] - s0[0], len(s0)))
    if (s0[0], s0[1] - s0[0], len(s0)) != (first, gap, per):
        fails.append("%s: the closed form gives site 1 from step %d every %d (%d releases), the case says %d, %d, %d"
                     % (tag, s0[0], s0[1] - s0[0], len(s0), first, gap, per))
    if len(got) != len(want):
        fails.append("T1 %s: %d releases, expected %d" % (tag, len(got), len(want)))
        continue
    bad, turn = [], [0] * NR
    for r, w in zip(got, want):
        pt = pts[w["site"]][turn[w["site"]] % len(pts[w["site"]])]
        turn[w["site"]] += 1
        if r["ID"] != w["ID"] or it.rel(r["time"], w["t"]) > 1e-12 or it.rel(r["M"], w["M"]) > 1e-12:
            bad.append("ID %d time %.16e M %.16e, expected %d %.16e %.16e" % (r["ID"], r["time"], r["M"], w["ID"],
                                                                             w["t"], w["M"]))
        if [r["X"], r["Y"], r["Z"]] != pt:
            bad.append("ID %d at %r, the site's point %r" % (r["ID"], [r["X"], r["Y"], r["Z"]], pt))
        if max(abs(r[k] - c) for k, c in zip(("U", "V", "W"), vel)) > 1e-12:
            bad.append("ID %d velocity %r, expected %r" % (r["ID"], [r["U"], r["V"], r["W"]], vel))
    if bad:
        fails.append("T1 %s: %s" % (tag, "; ".join(bad[:3])))
    rate = GP * sum(AREA)
    eM = eP = 0.0
    for s in range(1, NSTEP + 1):
        inj = d["INJ"].get(s)
        if inj is None:
            fails.append("T2 %s: no INJ line at step %d" % (tag, s))
            break
        eM = max(eM, it.rel(inj[0] + inj[5], rate * DT * s))
        if inj[0] > 0.0:
            eP = max(eP, max(abs(inj[1 + i] - vel[i] * inj[0]) for i in range(3)) / inj[0])
    print("  T2 %s: mass + pending %.1e relative; momentum %.1e of the mass" % (tag, eM, eP))
    if not (eM <= 1e-12 and eP <= 1e-12):
        fails.append("T2 %s: mass + pending %.3e, momentum %.3e (> 1e-12)" % (tag, eM, eP))
    ext = it.rows(os.path.join(dd, "OUTPUT", "outloc-A.bin"))
    print("  T3 %s: %d exits, %d expected" % (tag, len(ext), len(wext)))
    if [r["ID"] for r in ext] != [w["ID"] for w in wext]:
        fails.append("T3 %s: exit IDs %r, expected %r" % (tag, [r["ID"] for r in ext][:6], [w["ID"] for w in wext][:6]))

it.finish(fails, "step-inj-wedge", "the release train of 403 sites on a wedge inlet: rate, cadence, frame")

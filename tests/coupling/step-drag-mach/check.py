#!/usr/bin/env python3
"""step-drag-mach: the step bound's drag factor of the Mach-dependent laws against the slope of each law along the slip.

Per law (Carlson-Hoglund, Henderson, Crowe, Hermsen) `stepdrive factor points.txt` prints drag_factor at each point's
Reynolds number, slip Mach number and Tp/Tg (an empty population on the box deck of tools/make_box_case.py, NoHeat,
gas order 1). ../../tools/mach_drag.py holds the laws as docs/theory/physics/exchange/drag.md states them and their
slope 1 + dln(Cd Re)/dln w along the slip (Re and Ma both proportional to the slip; gamma and Tp/Tg fixed), by central
differences: the oracle, written from the page, not from Lib_Drag.f90. Henderson's factor comes in three tiers of
Tp/Tg (up to 20, 100, 1000), the smallest that holds the point's Tp/Tg.
  B  bound: the factor >= the slope at every point: a grid (Re 1e-6 .. 1e8, Ma 0 and 1e-5 .. 10, 20 per decade, gamma
     1.4, Tp/Tg 1; Henderson also at Tp/Tg 100 and 1000), random states (Re 1e-6 .. 1e8, Ma 0 or 1e-6 .. 10, gamma
     1 .. 5/3, Tp/Tg 0 .. 1000, Crowe and Hermsen 0 .. 1e6), points beside the branch ends (Ma 1 and 1.75, Re 1000),
     above the last Reynolds node (Re 1e8 .. 1e12) and at the box's ends (gamma 1 and 5/3, Tp/Tg at each tier's top
     and from 1e-9 to 1e-3)
  M  monotone: on each grid the factor never decreases with Re or with Ma; with B it bounds the slope of every parcel
     with Re <= Re_max and Ma <= Ma_max (the population's)
  T  Henderson's tiers: the factor at Tp/Tg 20, 100 and 1000 is that at 1, 20 (1 + 1e-9) and 100 (1 + 1e-9), each tier
     at least the one below at every node
  C  conservative: on the grid (gamma 1.4, Tp/Tg 1) the factor over the exact running maximum of the slope over the
     grid's nodes up to (Re, Ma): median <= 1.01, worst <= 1.6 (printed with the factor over the slope itself);
     Henderson at Tp/Tg 100 and 1000 (gamma 1.4): median <= 1.01, worst <= 2
  S  stateless: one process asked at Tp/Tg 150, then 5, gives at 5 the factor of a process asked at 5 alone (at the
     node where Henderson's third tier is largest over its first)
  X  a slip Mach number of 10.5 stops the run ("exceeds 10.0"), 10 does not; under Henderson a Tp/Tg of 1000.5 stops
     it ("exceeds 1000.0"), 1000 does not
  N  Henderson: one notice per tier above the first (at Tp/Tg 25 and 30: "up to Tp/Tg 100.0"; at 150 and 300: "1000.0"),
     none at 20
Usage: check.py <stepdrive>"""
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import mach_drag as md
import step_tools as st

TOPS = (20.0, 100.0, 1000.0)
fails = []
drv = os.path.abspath(sys.argv[1])
ini0 = open(os.path.join(HERE, "..", "step-books-ord2", "input.ini")).read()
for k in ("gas-order      = 2", "drag          = Stokes", "heat-transfer = Stokes"):
    assert ini0.count(k) == 1
deck = os.path.join(HERE, "OUTPUT", "deck")
os.makedirs(deck, exist_ok=True)
subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), deck, "--rho", "12",
                "--ug", "14", "--no-inlet"], check=True, stdout=subprocess.DEVNULL)
for f in ("phase.txt", "properties.dat"):
    os.symlink(os.path.join("..", "..", "..", "..", "common", f), os.path.join(deck, f))

# the points: grid, random states, branch ends, above the last Reynolds node, the box's ends
rng = np.random.default_rng(20261216)
gre = 10.0 ** (-6.0 + np.arange(281) / 20.0)
gma = np.concatenate([[0.0], 10.0 ** (-5.0 + np.arange(121) / 20.0)])
GR, GM = np.meshgrid(gre, gma, indexing="ij")
NG = GR.size
n = 30000
rre = 10.0 ** rng.uniform(-6.0, 8.0, n)
rma = np.where(rng.random(n) < 0.03, 0.0, 10.0 ** rng.uniform(-6.0, 1.0, n))
rg = rng.uniform(1.0, 5.0 / 3.0, n)
ru = rng.random(n)
kn = 2000
kre = np.concatenate([10.0 ** rng.uniform(-6.0, 8.0, 2 * kn), 1000.0 * (1.0 + rng.uniform(-0.05, 0.05, kn))])
kma = np.concatenate([1.0 - 10.0 ** rng.uniform(-9.0, -1.0, kn), 1.75 * (1.0 + rng.uniform(-0.05, 0.05, kn)),
                      10.0 ** rng.uniform(-4.0, 1.0, kn)])
kg = rng.uniform(1.0, 5.0 / 3.0, 3 * kn)
ku = rng.random(3 * kn)
bre = 10.0 ** rng.uniform(8.0, 12.0, kn)
bma = 10.0 ** rng.uniform(-4.0, 1.0, kn)
bg = rng.uniform(1.0, 5.0 / 3.0, kn)
bu = rng.random(kn)
en = 6000
ere = 10.0 ** rng.uniform(-6.0, 8.0, en)
ema = np.where(rng.random(en) < 0.03, 0.0, 10.0 ** rng.uniform(-6.0, 1.0, en))
eg = np.where(np.arange(en) % 2 == 0, 1.0, 5.0 / 3.0)
etiny = 10.0 ** rng.uniform(-9.0, -3.0, en // 2)
# Henderson's grids above the first tier, and at the tiers' edges
HG = (100.0, 1000.0, 20.0, 20.0 * (1.0 + 1e-9), 100.0 * (1.0 + 1e-9))


def trs(u, top):
    """Tp/Tg from uniform deviates: 5 % at 0, the rest log-uniform 1e-3 .. top"""
    return np.where(u < 0.05, 0.0, 10.0 ** (-3.0 + (u - 0.05) / 0.95 * (math.log10(top) + 3.0)))


def deck_dir(law, tag):
    dd = os.path.join(HERE, "OUTPUT", tag)
    os.makedirs(os.path.join(dd, "OUTPUT"), exist_ok=True)
    ini = ini0.replace("gas-order      = 2", "gas-order      = 1").replace("drag          = Stokes",
                                                                         "drag          = %s" % law)
    open(os.path.join(dd, "input.ini"), "w").write(ini.replace("heat-transfer = Stokes", "heat-transfer = NoHeat"))
    open(os.path.join(dd, "pop.txt"), "w").write("material x y z u v w T d N\n")
    if not os.path.islink(os.path.join(dd, "INPUT")):
        os.symlink(deck, os.path.join(dd, "INPUT"))
    return dd


def factors(law, tag, re, ma, tr, expect_rc=0):
    dd = deck_dir(law, tag)
    with open(os.path.join(dd, "points.txt"), "w") as f:
        for a, b, c in zip(re, ma, tr):
            f.write("%r %r %r\n" % (float(a), float(b), float(c)))
    here = os.getcwd()
    os.chdir(dd)
    rc, out, err, log = st.run(drv, ["factor", "points.txt"], "factor", expect_rc=expect_rc, fails=fails)
    os.chdir(here)
    got = np.array([float(ln.split()[4]) for ln in log if ln.startswith("FACTOR ")])
    return rc, out, err, got


def stop_line(out, err, word):
    """the line of the run's output that carries word (gfortran follows an error stop with a backtrace)"""
    return next((ln.strip() for ln in (out + err).splitlines() if word in ln), "")


def runmax_ratio(F, s):
    """the factor over the exact running maximum of the slope on the grid, and over the slope itself"""
    sg = np.where(np.isfinite(s), s, 1.0).reshape(GR.shape)
    ex = np.maximum.accumulate(np.maximum.accumulate(np.maximum(sg, 1.0), axis=0), axis=1)
    T = F.reshape(GR.shape)
    return T / np.maximum(sg, 1.0), T / ex


pre, pma = 5.0, 1.0
for law in md.LAWS:
    hd = law == "Henderson"
    trtop = TOPS[-1] if hd else 1.0e6
    rtr, ktr, btr = trs(ru, trtop), trs(ku, trtop), trs(bu, trtop)
    etr = np.concatenate([np.resize(np.array(TOPS if hd else (20.0, 1000.0, 1.0e6)), en - en // 2), etiny])
    hg = HG if hd else ()
    re = np.concatenate([GR.ravel(), rre, kre, bre, ere] + [GR.ravel()] * len(hg))
    ma = np.concatenate([GM.ravel(), rma, kma, bma, ema] + [GM.ravel()] * len(hg))
    tr = np.concatenate([np.ones(NG), rtr, ktr, btr, etr] + [np.full(NG, t) for t in hg])
    gm = np.concatenate([np.full(NG, 1.4), rg, kg, bg, eg] + [np.full(NG, 1.4)] * len(hg))
    tag = law.lower().replace("-", "")
    rc, out, err, F = factors(law, tag, re, ma, tr)
    if rc != 0 or F.size != re.size:
        fails.append("%s: %d factors for %d points (rc %d)" % (law, F.size, re.size, rc))
        continue
    nb = NG + n + 3 * kn + kn + en + 2 * NG * hd
    s = np.full(re.size, np.nan)
    s[:nb] = md.slope(law, re[:nb], ma[:nb], gm[:nb], tr[:nb])
    ok = np.isfinite(s[:nb])
    q = np.where(ok, s[:nb] / F[:nb], 0.0)
    k = int(np.argmax(q))
    o = [0, NG, NG + n, NG + n + 3 * kn, NG + n + 4 * kn, NG + n + 4 * kn + en]
    parts = [("grid", o[0], o[1]), ("random", o[1], o[2]), ("branch ends", o[2], o[3]), ("Re > 1e8", o[3], o[4]),
             ("box ends", o[4], o[5])]
    if hd:
        parts += [("grid Tp/Tg 100", o[5], o[5] + NG), ("grid Tp/Tg 1000", o[5] + NG, o[5] + 2 * NG)]
    print("  %s: %d points, %d slopes not finite; the slope over the factor: %s" % (
        law, nb, int((~ok).sum()), ", ".join("%s %.6f" % (nm, q[a:b].max()) for nm, a, b in parts)))
    if q[k] > 1.0:
        fails.append("B %s: the slope %.6f exceeds the factor %.6f by %.3e at Re %.6g Ma %.6g gamma %.4f Tp/Tg %.4g"
                     % (law, s[k], F[k], q[k] - 1.0, re[k], ma[k], gm[k], tr[k]))
    grids = [("Tp/Tg 1", 0)] + ([("Tp/Tg 100", o[5]), ("Tp/Tg 1000", o[5] + NG)] if hd else [])
    for nm, a in grids:
        T = F[a:a + NG].reshape(GR.shape)
        dr, dm = np.diff(T, axis=0).min(), np.diff(T, axis=1).min()
        if dr < 0.0 or dm < 0.0:
            i, j = np.unravel_index(int(np.argmin(np.minimum(np.diff(T, axis=0)[:, :-1], np.diff(T, axis=1)[:-1, :]))),
                                    (GR.shape[0] - 1, GR.shape[1] - 1))
            fails.append("M %s %s: the factor decreases along Re (%.3e) or Ma (%.3e), near Re %.4g Ma %.4g"
                         % (law, nm, dr, dm, GR[i, j], GM[i, j]))
    for nm, a in grids:
        x, b = runmax_ratio(F[a:a + NG], s[a:a + NG])
        lim = (1.01, 1.6) if a == 0 else (1.01, 2.0)
        print("    conservative (gamma 1.4, %s): factor / slope median %.4f, 90%% %.4f, worst %.4f; factor / running "
              "maximum median %.4f, 90%% %.4f, worst %.4f (Re %.3g Ma %.3g)" % (
                  nm, np.median(x), np.percentile(x, 90), x.max(), np.median(b), np.percentile(b, 90), b.max(),
                  GR.ravel()[np.argmax(b)], GM.ravel()[np.argmax(b)]))
        if not (np.median(b) <= lim[0] and b.max() <= lim[1]):
            fails.append("C %s %s: the factor over the running maximum: median %.4f, worst %.4f"
                         % (law, nm, np.median(b), b.max()))
    if hd:
        t1, t2, t3 = F[:NG], F[o[5]:o[5] + NG], F[o[5] + NG:o[5] + 2 * NG]
        e20, e20p, e100p = (F[o[5] + (2 + i) * NG:o[5] + (3 + i) * NG] for i in range(3))
        r21, r32 = t2 / t1, t3 / t2
        print("    tiers: the second over the first up to %.4f (Re %.3g Ma %.3g), the third over the second up to %.4f "
              "(Re %.3g Ma %.3g)" % (r21.max(), GR.ravel()[np.argmax(r21)], GM.ravel()[np.argmax(r21)], r32.max(),
                                     GR.ravel()[np.argmax(r32)], GM.ravel()[np.argmax(r32)]))
        if not (np.array_equal(e20, t1) and np.array_equal(e20p, t2) and np.array_equal(e100p, t3)):
            fails.append("T: the factor at Tp/Tg 20, 20+, 100+ is not that of the first, second, third tier")
        if r21.min() < 1.0 or r32.min() < 1.0 or r21.max() < 1.2 or r32.max() < 1.2:
            fails.append("T: a tier below the one under it (%.4f, %.4f) or none above it (%.4f, %.4f)"
                         % (r21.min(), r32.min(), r21.max(), r32.max()))
        kq = int(np.argmax(t3 / t1))
        pre, pma = GR.ravel()[kq], GM.ravel()[kq]
    nn = (out.count("table up to Tp/Tg  100.0"), out.count("table up to Tp/Tg 1000.0"),
          sum(1 for ln in out.splitlines() if "Tp/Tg" in ln))
    if nn != ((1, 1, 2) if hd else (0, 0, 0)):
        fails.append("N %s: the scan's notices (tier 2, tier 3, any) %s" % (law, nn))

# S: one process at Tp/Tg 150 then 5, against one at 5 alone
rc, out, err, Fa = factors("Henderson", "seq", [pre, pre], [pma, pma], [150.0, 5.0])
rc, out, err, Fb = factors("Henderson", "fresh", [pre], [pma], [5.0])
print("  stateless at Re %.4g Ma %.4g: factor at Tp/Tg 150 %.6f, then at 5 %.17g; at 5 alone %.17g"
      % (pre, pma, Fa[0], Fa[1], Fb[0]))
if Fa.size != 2 or Fb.size != 1 or Fa[1] != Fb[0] or not Fa[0] > Fa[1]:
    fails.append("S: the factor at Tp/Tg 5 after one at 150 differs from that of a fresh process (or 150 is not above)")
# X: above Mach 10 the run stops, Mach 10 itself is in the table; Henderson above Tp/Tg 1000 likewise
rc, out, err, F = factors("Crowe", "top-10", [100.0], [10.0], [1.0])
if rc != 0 or F.size != 1:
    fails.append("X: Mach 10 refused (rc %d, %d factors)" % (rc, F.size))
rc, out, err, F = factors("Crowe", "top-10.5", [100.0], [10.5], [1.0], expect_rc=None)
txt = stop_line(out, err, "exceeds")
print("  slip Mach number 10.5: rc %d, %s" % (rc, txt))
if rc == 0 or "10.0" not in txt:
    fails.append("X: a slip Mach number of 10.5 not refused (rc %d)" % rc)
rc, out, err, F = factors("Henderson", "tr-1000", [10.0], [1.5], [1000.0])
if rc != 0 or F.size != 1:
    fails.append("X: Tp/Tg 1000 refused under Henderson (rc %d, %d factors)" % (rc, F.size))
rc, out, err, F = factors("Henderson", "tr-1000.5", [10.0], [1.5], [1000.5], expect_rc=None)
txt = stop_line(out, err, "exceeds")
print("  Henderson at Tp/Tg 1000.5: rc %d, %s" % (rc, txt))
if rc == 0 or "1000.0" not in txt:
    fails.append("X: a Tp/Tg of 1000.5 not refused under Henderson (rc %d)" % rc)
# N: Henderson's notice once per tier above the first, none at 20
cnt = {}
for tg, t in (("tr-20", [20.0, 20.0]), ("tr-25", [25.0, 30.0]), ("tr-150", [150.0, 300.0]),
              ("tr-both", [25.0, 150.0, 30.0, 300.0])):
    rc, out, err, F = factors("Henderson", tg, [1000.0] * len(t), [0.5, 0.9] * (len(t) // 2), t)
    cnt[tg] = (out.count("table up to Tp/Tg  100.0"), out.count("table up to Tp/Tg 1000.0"))
print("  Henderson notices (tier 2, tier 3): %s" % ", ".join("%s %d %d" % ((k,) + v) for k, v in cnt.items()))
if cnt != {"tr-20": (0, 0), "tr-25": (1, 0), "tr-150": (0, 1), "tr-both": (1, 1)}:
    fails.append("N: the notices per tier are %s" % cnt)

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-drag-mach: the drag factor of the Mach-dependent laws bounds their slope along the slip")

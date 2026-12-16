#!/usr/bin/env python3
"""step-drag-mach: the step bound's drag factor of the Mach-dependent laws against the slope of each law along the slip.

Per law (Carlson-Hoglund, Henderson, Crowe, Hermsen) `stepdrive factor points.txt` prints drag_factor at each point's
Reynolds number, slip Mach number and Tp/Tg (an empty population on the box deck of tools/make_box_case.py, NoHeat,
gas order 1). ../../tools/mach_drag.py holds the laws as docs/theory/physics/exchange/drag.md states them and their
slope 1 + dln(Cd Re)/dln w along the slip (Re and Ma both proportional to the slip; gamma and Tp/Tg fixed), by central
differences: the oracle, written from the page, not from Lib_Drag.f90.
  B  bound: the factor >= the slope at every point: a grid (Re 1e-6 .. 1e8, Ma 0 and 1e-5 .. 10, 20 per decade, gamma
     1.4, Tp/Tg 1), random states (Re 1e-6 .. 1e8, Ma 0 or 1e-6 .. 10, gamma 1 .. 5/3, Tp/Tg 0 .. 20; Crowe and
     Hermsen 0 .. 1000), points beside the branch ends (Ma 1 and 1.75, Re 1000) and above the last Reynolds node
     (Re 1e8 .. 1e12)
  M  monotone: on the grid the factor never decreases with Re or with Ma; with B it bounds the slope of every parcel
     with Re <= Re_max and Ma <= Ma_max (the population's)
  C  conservative: on the grid (gamma 1.4, Tp/Tg 1) the factor over the exact running maximum of the slope over the
     grid's nodes up to (Re, Ma): median <= 1.01, worst <= 1.6 (printed with the factor over the slope itself)
  X  a slip Mach number of 10.5 stops the run ("exceeds 10"); 10 does not
  N  Henderson: one notice at Tp/Tg 25 and 30 (above 20), none at 20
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

# the points: grid, random states, branch ends, above the last Reynolds node
rng = np.random.default_rng(20261216)
gre = 10.0 ** (-6.0 + np.arange(281) / 20.0)
gma = np.concatenate([[0.0], 10.0 ** (-5.0 + np.arange(121) / 20.0)])
GR, GM = np.meshgrid(gre, gma, indexing="ij")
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


def trs(u, top):
    """Tp/Tg from uniform deviates: 5 % at 0, the rest log-uniform 1e-3 .. top"""
    return np.where(u < 0.05, 0.0, 10.0 ** (-3.0 + (u - 0.05) / 0.95 * (math.log10(top) + 3.0)))


def factors(law, tag, re, ma, tr, expect_rc=0):
    dd = os.path.join(HERE, "OUTPUT", tag)
    os.makedirs(os.path.join(dd, "OUTPUT"), exist_ok=True)
    ini = ini0.replace("gas-order      = 2", "gas-order      = 1").replace("drag          = Stokes",
                                                                         "drag          = %s" % law)
    open(os.path.join(dd, "input.ini"), "w").write(ini.replace("heat-transfer = Stokes", "heat-transfer = NoHeat"))
    open(os.path.join(dd, "pop.txt"), "w").write("material x y z u v w T d N\n")
    if not os.path.islink(os.path.join(dd, "INPUT")):
        os.symlink(deck, os.path.join(dd, "INPUT"))
    with open(os.path.join(dd, "points.txt"), "w") as f:
        for a, b, c in zip(re, ma, tr):
            f.write("%r %r %r\n" % (float(a), float(b), float(c)))
    here = os.getcwd()
    os.chdir(dd)
    rc, out, err, log = st.run(drv, ["factor", "points.txt"], "factor", expect_rc=expect_rc, fails=fails)
    os.chdir(here)
    got = np.array([float(ln.split()[4]) for ln in log if ln.startswith("FACTOR ")])
    return rc, out, err, got


for law in md.LAWS:
    trtop = 20.0 if law == "Henderson" else 1000.0
    rtr, ktr, btr = trs(ru, trtop), trs(ku, trtop), trs(bu, trtop)
    re = np.concatenate([GR.ravel(), rre, kre, bre])
    ma = np.concatenate([GM.ravel(), rma, kma, bma])
    tr = np.concatenate([np.ones(GR.size), rtr, ktr, btr])
    gm = np.concatenate([np.full(GR.size, 1.4), rg, kg, bg])
    tag = law.lower().replace("-", "")
    rc, out, err, F = factors(law, tag, re, ma, tr)
    if rc != 0 or F.size != re.size:
        fails.append("%s: %d factors for %d points (rc %d)" % (law, F.size, re.size, rc))
        continue
    s = md.slope(law, re, ma, gm, tr)
    ok = np.isfinite(s)
    q = np.where(ok, s / F, 0.0)
    k = int(np.argmax(q))
    parts = (("grid", 0, GR.size), ("random", GR.size, GR.size + n), ("branch ends", GR.size + n, GR.size + n + 3 * kn),
             ("Re > 1e8", GR.size + n + 3 * kn, re.size))
    print("  %s: %d points, %d slopes not finite; the slope over the factor: %s" % (
        law, re.size, int((~ok).sum()), ", ".join("%s %.6f" % (nm, q[a:b].max()) for nm, a, b in parts)))
    if q[k] > 1.0:
        fails.append("B %s: the slope %.6f exceeds the factor %.6f by %.3e at Re %.6g Ma %.6g gamma %.4f Tp/Tg %.4g"
                     % (law, s[k], F[k], q[k] - 1.0, re[k], ma[k], gm[k], tr[k]))
    T = F[:GR.size].reshape(GR.shape)
    dr, dm = np.diff(T, axis=0).min(), np.diff(T, axis=1).min()
    if dr < 0.0 or dm < 0.0:
        i, j = np.unravel_index(int(np.argmin(np.minimum(np.diff(T, axis=0)[:, :-1], np.diff(T, axis=1)[:-1, :]))),
                                (GR.shape[0] - 1, GR.shape[1] - 1))
        fails.append("M %s: the factor decreases along Re (%.3e) or Ma (%.3e), near Re %.4g Ma %.4g"
                     % (law, dr, dm, GR[i, j], GM[i, j]))
    sg = np.where(np.isfinite(s[:GR.size]), s[:GR.size], 1.0).reshape(GR.shape)
    ex = np.maximum.accumulate(np.maximum.accumulate(np.maximum(sg, 1.0), axis=0), axis=1)
    a, b = T / np.maximum(sg, 1.0), T / ex
    print("    conservative (gamma 1.4, Tp/Tg 1): factor / slope median %.4f, 90%% %.4f, worst %.4f; factor / running "
          "maximum median %.4f, 90%% %.4f, worst %.4f (Re %.3g Ma %.3g)" % (
              np.median(a), np.percentile(a, 90), a.max(), np.median(b), np.percentile(b, 90), b.max(),
              GR.ravel()[np.argmax(b)], GM.ravel()[np.argmax(b)]))
    if not (np.median(b) <= 1.01 and b.max() <= 1.6):
        fails.append("C %s: the factor over the running maximum: median %.4f, worst %.4f" % (law, np.median(b), b.max()))
    if "Tp/Tg" in out:
        fails.append("N %s: a notice in the scan" % law)

# X: above Mach 10 the run stops; Mach 10 itself is in the table
rc, out, err, F = factors("Crowe", "top-10", [100.0], [10.0], [1.0])
if rc != 0 or F.size != 1:
    fails.append("X: Mach 10 refused (rc %d, %d factors)" % (rc, F.size))
rc, out, err, F = factors("Crowe", "top-10.5", [100.0], [10.5], [1.0], expect_rc=None)
txt = out + err
print("  slip Mach number 10.5: rc %d, %s" % (rc, (txt.strip().splitlines() or [""])[-1].strip()))
if rc == 0 or "exceeds" not in txt or "10.0" not in txt:
    fails.append("X: a slip Mach number of 10.5 not refused (rc %d)" % rc)
# N: Henderson's Tp/Tg notice once above 20, none at 20
rc, out, err, F = factors("Henderson", "tr-20", [1000.0, 1000.0], [0.5, 0.9], [20.0, 20.0])
n20 = out.count("Tp/Tg 20")
rc, out, err, F = factors("Henderson", "tr-25", [1000.0, 1000.0], [0.5, 0.9], [25.0, 30.0])
n25 = out.count("Tp/Tg 20")
print("  Henderson notices: %d at Tp/Tg 20, %d at 25 and 30" % (n20, n25))
if n20 != 0 or n25 != 1:
    fails.append("N: %d notices at Tp/Tg 20 (expected 0), %d at 25 and 30 (expected 1)" % (n20, n25))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-drag-mach: the drag factor of the Mach-dependent laws bounds their slope along the slip")

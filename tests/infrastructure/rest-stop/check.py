#!/usr/bin/env python3
"""rest-stop: streams the drag brings to rest in a gas at rest end at the closed-form stop, in the time the drag
takes, not in the residence the distance to the next face over the speed would give (src/lib/Lib_Integration.f90
restTime). 251 database streams of 20 um, Stokes drag, from (x0, y0, z0) = (11.5925 mm, 1e-7 m, 23.7 mm) along +y at
v0 = 0.50, 0.51, ... 3.00 m/s, one run per leg:
  o1-3d  this case's own run: stuck-cell's box (60 x 5 x 5 cells of 2.5 x 10 x 10 mm, the gas at rest), gas order 1
  o2-3d  the same box at gas order 2 (mollify off)
  o1-2d  a planar box with rows of 5 mm and the gas at rest (tools/make_box_case.py --no-inlet --nz 1 --ug 0
         --ny 10, written into OUTPUT/), gas order 1
  o2-2d  the planar box at gas order 2
The streams stop between y = 1.82 and 10.93 mm: across geometry faces (10 mm and 5 mm rows) and dual faces (5 mm and
2.5 mm), some just before they stop. Stokes drag in the gas at rest, tau = rho_p d^2 / (18 mu): v = v0 exp(-t/tau),
the stop at y0 + v0 tau, the speed at the solver's rest speed 1e-8 m/s at t_r = tau ln(v0 / 1e-8).
Per leg:
  S1  the run exits 0 without the record guard's stop; one exit record per stream (IDs 1..251)
  S2  every record at x0, z0 and y0 + v0 tau to 1e-6 m (the record's digits)
  S3  every record's time in [t_r, t_r + tau + 10 x 20 x 1e-3 s + 1e-6 s]: the segment in which the speed falls to
      1e-8 m/s ends at most one tau after it (the bound ends it tau (ln(|v| / 1e-8) + 1) after its start, and under
      Stokes drag that is t_r + tau), then the stuck ending comes at the 11th segment without a crossing: at most 10
      more of 20 rest steps of 1e-3 s; 1e-6 s for the integration's error on the speed the bound starts from
"""
import math
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "..", "tools")
sys.path.insert(0, TOOLS)
import datcols  # noqa: E402
import make_box_case as mbc  # noqa: E402

IGLOO = os.environ.get("IGLOO_EXE", os.path.abspath(os.path.join(HERE, "..", "..", "..", "bin", "IGLOO")))
INI = open(os.path.join(HERE, "input.ini")).read()
MU = dict(mbc.GAS_VARS)["MIL"]
RHO_P = float(open(os.path.join(HERE, "..", "..", "common", "properties.dat")).read().split("\n")[4].split()[2])
DIAM = float(re.search(r"(?m)^diam\s*=\s*(\S+)", INI).group(1))
TAU = RHO_P * DIAM ** 2 / (18.0 * MU)
V_REST, DT_REST, SEG, N_REST = 1e-8, 1e-3, 20, 10     # rest speed, rest step, steps per segment, rest segments
T_TOL = 1e-6
X0, Y0, Z0 = (float(re.search(r"(?m)^%s\s*=\s*(\S+)" % k, INI).group(1)) for k in "xyz")
V0 = [float(v) for v in re.search(r"(?m)^vp\s*=\s*(.*)$", INI).group(1).split()]
fails = []


def deck2d():
    d = os.path.join(HERE, "OUTPUT", "deck-2d")
    os.makedirs(d, exist_ok=True)
    subprocess.run([sys.executable, os.path.join(TOOLS, "make_box_case.py"), d, "--no-inlet", "--nz", "1", "--ug", "0",
                    "--ny", "10"], check=True, stdout=subprocess.DEVNULL)
    for f in ("phase.txt", "properties.dat"):
        if not os.path.lexists(os.path.join(d, f)):
            os.symlink(os.path.join("..", "..", "..", "..", "common", f), os.path.join(d, f))
    return d


def run_leg(tag, deck, order):
    """this case's input.ini at gas order `order` on deck; run in OUTPUT/legs/<tag>/"""
    d = os.path.join(HERE, "OUTPUT", "legs", tag)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, "OUTPUT"))
    os.symlink(deck, os.path.join(d, "INPUT"))
    ini, n = re.subn(r"(?m)^gas-order\s*=.*$", "gas-order   = %d" % order, INI)
    assert n == 1
    open(os.path.join(d, "input.ini"), "w").write(ini)
    with open(os.path.join(d, "run_out.txt"), "w") as o, open(os.path.join(d, "run_err.txt"), "w") as e:
        rc = subprocess.run([IGLOO], cwd=d, stdout=o, stderr=e).returncode
    if rc != 0:
        fails.append("S1 %s: the run exited %d" % (tag, rc))
    return d


def judge(tag, d):
    log = open(os.path.join(d, "run_out.txt")).read()
    if "GiB of" in log:
        fails.append("S1 %s: the run stops on the record guard: %s" % (tag, re.search(r"parcel .*? records", log).group(0)))
    f = os.path.join(d, "OUTPUT", "outloc-A.dat")
    ends = datcols.rows(f) if os.path.exists(f) else []
    ids = sorted(e["ID"] for e in ends)
    if ids != list(range(1, len(V0) + 1)):
        fails.append("S1 %s: %d exit records, IDs %s, expected one per stream (1..%d)"
                     % (tag, len(ends), "%d..%d" % (ids[0], ids[-1]) if ids else "none", len(V0)))
        return
    nbad2, nbad3, worst, lo, hi, late = 0, 0, 0.0, math.inf, -math.inf, []
    top = TAU + N_REST * SEG * DT_REST + T_TOL
    for e in ends:
        v0 = V0[e["ID"] - 1]
        dy = max(abs(e["X"] - X0), abs(e["Y"] - (Y0 + v0 * TAU)), abs(e["Z"] - Z0))
        worst = max(worst, dy)
        if dy > 1e-6:
            nbad2 += 1
            if nbad2 <= 5:
                fails.append("S2 %s: v0 %.2f ends at (%.6f, %.6f, %.6f), the closed form (%.6f, %.6f, %.6f)"
                             % (tag, v0, e["X"], e["Y"], e["Z"], X0, Y0 + v0 * TAU, Z0))
        x = e["time"] - TAU * math.log(v0 / V_REST)
        lo, hi = min(lo, x), max(hi, x)
        if not 0.0 <= x <= top:
            nbad3 += 1
            late.append((x, v0, e["time"]))
    if nbad2 > 5:
        fails.append("S2 %s: %d streams off the closed form in all" % (tag, nbad2))
    if late:
        late.sort(reverse=True)
        fails.append("S3 %s: %d of %d exit times outside t_r + [0, %.6f] s (tau %.6e s); the worst: %s"
                     % (tag, nbad3, len(ends), top, TAU,
                        ", ".join("v0 %.2f at %.6e s (t - t_r = %.6e s)" % (v, t, x) for x, v, t in late[:4])))
    print("  %s: %d exit records, worst |position - closed form| %.2e m, t - t_r in [%.6f, %.6f] s (bound %.6f s)"
          % (tag, len(ends), worst, lo, hi, top))


d2 = deck2d()
for tag, d in (("o1-3d", HERE), ("o2-3d", run_leg("o2-3d", os.path.join(HERE, "INPUT"), 2)),
               ("o1-2d", run_leg("o1-2d", d2, 1)), ("o2-2d", run_leg("o2-2d", d2, 2))):
    if not any(f.startswith("S1 %s: the run exited" % tag) for f in fails):
        judge(tag, d)

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] rest-stop: %d streams per leg stop at y0 + v0 tau and end within tau + %g s of the time their speed "
      "reaches the rest speed, at both gas orders, in 3-D and planar boxes" % (len(V0), N_REST * SEG * DT_REST))

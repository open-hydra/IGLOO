#!/usr/bin/env python3
"""dual-face-tie: database streams that start on a face, an edge or a node of the gas dual mesh (gas order 2) take the
dual cell of the face rule (src/lib/obj_particles.f90 ruleDualCell, geometry.f90 dualTieState and pickTie): among the
cells holding the point, those the velocity points into, then, where it has no component across a face, those the gas
velocity at the point points into, then the one whose centre (the mean of its nodes) is closer, then the lowest index
-- at the injection and at every crossing after it. The deposit therefore lands on one side of the face only, and no
crossing is written at the injection.

Decks: this case's INPUT (sym-plane-skate's box: 60 x 5 x 5 cells of 2.5 x 10 x 10 mm, gas along +x at 10 m/s, no
inlet; deck A), a uniform planar deck (tools/make_box_case.py --no-inlet --nz 1; P2D) and a graded planar deck (the
same with --ygrade 0.8: each row 0.8 times as thick as the one below, 14.87 to 6.09 mm; P2G) and the uniform planar
deck with the gas velocity (10, 1, 0) m/s in every cell (P2V). One stream of 20 um per
run, x 0.2 cell past the centre of column 5 unless a node leg, mollify off, print-dcell 1. Rows, columns and layers
are the geometry cells' (1-based); the stream starts on the dual face through the centre of row 3 (and, in 3-D,
layer 3). A dual row spans two geometry rows: the upper one through row 3's centre covers rows 3 and 4, the lower one
rows 2 and 3.
  P2D-Y+  v (5, 0.5, 0): the upper dual row (velocity): row 2 gets no deposit
  P2D-Y-  v (5, -0.5, 0): the lower dual row (velocity): row 4 gets none
  P2D-Y0  v (5, 0, 0): equal centre distances, the lowest index: the lower dual row, row 4 none, rows 2 = 3
  P2D-N   on the node (centre of cell (5, 3)), v (5, 0.5, 0): column 4 and row 2 get none
  P2G-Y0  v (5, 0, 0): the upper dual row's centre is closer (4.35 against 5.41 mm): row 2 none
  P2G-Y-  v (5, -0.5, 0): the velocity before the distance: row 4 none
  P2G-N   on the node, v (5, 0, 0): the velocity along x, the closer centre along y: column 4 and row 2 none
  P2V-G+  at rest on the dual face: the gas (v = 1 m/s up) before the distance and the index: row 2 none
  P2X-Y0  v (5, 0, 0) on the uniform planar deck with the top of row 4 at y = 44 mm up to x = 0.05 m and 36 mm
          beyond: the lower dual row's centre is the closer one before (5 against 6 mm), the upper one's after (4
          against 5 mm), so the rule at the crossings moves the stream up: row 4 none in columns 6-18, row 2 none in
          24-60 (the neighbour across the exit face, the same row, would keep it below)
  A-E0    this case's own run: v (5, 0, 0) on the dual edge: the lowest index, row 4 and layer 4 none (rows 2 = 3,
          layers 2 = 3)
  A-E+-   v (5, 0.5, -0.5) on the edge: row 2 and layer 4 get none
  P2R-C9, P2R-C5  the uniform planar deck with rows of 5 mm and the gas at rest: blown from the wall y = 0 at
          1.67 m/s along +y from the centre of column 9 (5), a stream comes to rest on that column's dual face, held
          there within the containment band only (on the centre of column 5, inside its cell); P2R-C9+4ulp and
          P2R-C5+4ulp start 4 ulp right of the face: the left dual cell (the lowest index) holds them within the band
          only, whatever the last bits of the centres
Every leg at the face and with each coordinate on a face moved by -4 and +4 ulp:
  F1  the cells named get Fx = 0 exactly; the leg's other side cells Fx > 0 (the leg is not vacuous)
  F2  rows 2 = 3 (layers 2 = 3) to 1e-12 of the field's largest |Fx| where the leg says so
  F3  no trajectory row but the injection row within 1e-6 m of the injection point, no two consecutive rows at the
      same point
  F4  the three displacements write the same number of rows and the same Fx to F4_TOL of the field's largest |Fx|:
      7 times the largest response measured to the 4-ulp shift with the same cells (1.4e-6, P2D-Y0); a wrong cell
      moves Fx by 0.92 to 1.0 of it or changes the row count
The P2R legs, once each:
  R1  the run ends without the record guard's stop
  R2  one exit record, at x0 and at y0 + v0 tau to 1e-6 m (the record's digits): Stokes drag in the gas at rest,
      tau = rho_p d^2 / (18 mu)
  R3  its time between t_r = tau ln(v0 / 1e-8 m/s), when the speed reaches the solver's rest speed, and t_r plus 15
      segments of 20 rest steps (1e-3 s): the stuck ending comes 11 segments after it
If F4 is GREEN on a solver without the rule for P2D-Y0, the displacement did not reach the solver: raise SHIFT.
"""
import os
import re
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import datcols  # noqa: E402

IGLOO = os.environ.get("IGLOO_EXE", os.path.abspath(os.path.join(HERE, "..", "..", "..", "bin", "IGLOO")))
TRAJ, SOURCE = "OUTPUT/trajectories-A.dat", "OUTPUT/source.tec"
fails = []


def read_cells(path):
    """One-zone BLOCK-packed source.tec: cells (ni, nj, nk) and {cell variable: values, i fastest}."""
    txt = open(path).read()
    names = [n.strip('",') for n in re.search(r"VARIABLES\s*=(.*?)\n", txt).group(1).split()]
    names = [n for n in names if n]
    head, body = re.split(r"\n\s*ZONE", txt, maxsplit=1)[1].split("\n", 1)
    I, J, K = (int(re.search(r"\b%s\s*=\s*(\d+)" % c, head).group(1)) for c in "IJK")
    a, b = (int(x) for x in re.search(r"\[(\d+)-(\d+)\]\s*=\s*CELLCENTERED", head).groups())
    vals = [float(v) for v in body.split()]
    nnode, ncell = I * J * K, (I - 1) * (J - 1) * (K - 1)
    cells, pos = {}, 0
    for k, name in enumerate(names, 1):
        n = ncell if a <= k <= b else nnode
        if a <= k <= b:
            cells[name] = vals[pos:pos + n]
        pos += n
    if pos != len(vals):
        raise ValueError("%s: %d values, the layout needs %d" % (path, len(vals), pos))
    ni, nj, nk = I - 1, J - 1, K - 1
    return np.array(cells["Fx"]).reshape(max(nk, 1), nj, ni)   # [k, j, i], 0-based


def shift(x, k):
    for _ in range(abs(k)):
        x = float(np.nextafter(x, np.inf if k > 0 else -np.inf))
    return x


def run_leg(tag, deck, pos, vel):
    """the case's input.ini with the stream at pos, velocity vel, on deck; run in OUTPUT/legs/<tag>/"""
    d = os.path.join(HERE, "OUTPUT", "legs", tag)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, "OUTPUT"))
    os.symlink(deck, os.path.join(d, "INPUT"))
    ini = open(os.path.join(HERE, "input.ini")).read()
    for key, val in zip(("x", "y", "z", "up", "vp", "wp"), list(pos) + list(vel)):
        ini, n = re.subn(r"(?m)^%s\s*=.*$" % key, "%-5s = %r" % (key, val), ini)
        assert n == 1, key
    open(os.path.join(d, "input.ini"), "w").write(ini)
    with open(os.path.join(d, "run_out.txt"), "w") as o, open(os.path.join(d, "run_err.txt"), "w") as e:
        rc = subprocess.run([IGLOO], cwd=d, stdout=o, stderr=e).returncode
    if rc != 0:
        fails.append("%s: the run exited %d" % (tag, rc))
    return d


def judge(tag, d, pos, zero, pos_side, equal):
    """F1-F3 on run directory d; returns (rows, Fx) for F4"""
    fx = read_cells(os.path.join(d, SOURCE))
    scale = np.abs(fx).max()
    for what, sl in zero:
        if np.any(fx[sl] != 0.0):
            fails.append("F1 %s: %s gets Fx %.3e (largest |Fx| %.3e), expected none" % (tag, what, np.abs(fx[sl]).max(),
                                                                                     scale))
    for what, sl in pos_side:
        if not np.any(fx[sl] != 0.0):
            fails.append("F1 %s: %s gets no deposit: the leg is vacuous" % (tag, what))
    for what, sa, sb in equal:
        if np.abs(fx[sa] - fx[sb]).max() > 1e-12 * scale:
            fails.append("F2 %s: %s differ by %.3e of the largest |Fx|" % (tag, what,
                                                                         np.abs(fx[sa] - fx[sb]).max() / scale))
    zs = datcols.parcel_zones(os.path.join(d, TRAJ))
    rows = [(r["X"], r["Y"], r["Z"]) for z in zs for r in z["rows"]]
    x0 = np.array(rows[0])
    near = [i for i, r in enumerate(rows[1:], 1) if np.linalg.norm(np.array(r) - x0) < 1e-6]
    same = [i for i in range(1, len(rows)) if rows[i] == rows[i - 1]]
    if near or same:
        fails.append("F3 %s: %d row(s) within 1e-6 m of the injection, %d zero-length pair(s) of rows"
                     % (tag, len(near), len(same)))
    return len(rows), fx


A = os.path.join(HERE, "INPUT")
SHIFT = 4                                             # ulp; see the docstring's last line
F4_TOL = 1e-5                                         # F4, of the largest |Fx|; see the docstring
import make_box_case as mbc  # noqa: E402


def set_cells(path, name, value):
    """every cell value of variable name of a make_box_case solfile (one block, BLOCK packing) set to value"""
    lines = open(path).read().split("\n")
    h = next(i for i, ln in enumerate(lines) if "VARLOCATION" in ln) + 1
    names = re.findall(r'"([^"]+)"', next(ln for ln in lines if "VARIABLES" in ln))
    zl = next(ln for ln in lines if ln.strip().upper().startswith("ZONE"))
    I, J, K = (int(re.search(r"\b%s\s*=\s*(\d+)" % c, zl).group(1)) for c in "IJK")
    toks = [v for ln in lines[h:] for v in ln.split()]
    nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
    assert len(toks) == 3 * nn + (len(names) - 3) * nc, "solfile layout"
    off = 3 * nn + (names.index(name) - 3) * nc
    toks[off:off + nc] = ["%.17e" % value] * nc
    with open(path, "w") as o:
        o.write("\n".join(lines[:h]) + "\n" + "\n".join(toks) + "\n")


def set_top_of_row4(path, y_lo, y_hi, i_split):
    """the nodes of node row 4 (the top of geometry row 4) of a one-block make_box_case solfile moved to y_lo at node
    columns 0..i_split and to y_hi beyond, every layer"""
    lines = open(path).read().split("\n")
    h = next(i for i, ln in enumerate(lines) if "VARLOCATION" in ln) + 1
    zl = next(ln for ln in lines if ln.strip().upper().startswith("ZONE"))
    I, J, K = (int(re.search(r"\b%s\s*=\s*(\d+)" % c, zl).group(1)) for c in "IJK")
    toks = [v for ln in lines[h:] for v in ln.split()]
    nn = I * J * K
    for k in range(K):
        for i in range(I):
            toks[nn + i + I * (4 + J * k)] = "%.17e" % (y_lo if i <= i_split else y_hi)
    with open(path, "w") as o:
        o.write("\n".join(lines[:h]) + "\n" + "\n".join(toks) + "\n")


def deck(name, extra):
    d = os.path.join(HERE, "OUTPUT", name)
    os.makedirs(d, exist_ok=True)
    subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), d, "--no-inlet",
                    "--nz", "1"] + extra, check=True, stdout=subprocess.DEVNULL)
    for f in ("phase.txt", "properties.dat"):
        if not os.path.lexists(os.path.join(d, f)):
            os.symlink(os.path.join("..", "..", "..", "..", "common", f), os.path.join(d, f))
    return d


p2d = deck("deck-p2d", [])
p2g = deck("deck-p2g", ["--ygrade", "0.8"])
p2v = deck("deck-p2v", [])
set_cells(os.path.join(p2v, "solfile.tec"), "V", 1.0)
p2x = deck("deck-p2x", [])
set_top_of_row4(os.path.join(p2x, "solfile.tec"), 0.044, 0.036, 20)
p2r = deck("deck-p2r", ["--ny", "10", "--ug", "0"])     # rows of 5 mm, the gas at rest
YG3 = (mbc.node_y(2, 5, 0.8, None) + mbc.node_y(3, 5, 0.8, None)) / 2.0     # the centre of row 3, graded deck

R = lambda j: (slice(None), j - 1, slice(None))       # geometry row j, every column and layer
C = lambda i: (slice(None), slice(None), i - 1)       # column i
L = lambda k: (k - 1, slice(None), slice(None))       # layer k
RC = lambda j, a, b: (slice(None), j - 1, slice(a - 1, b))   # row j, columns a..b
#        tag      deck  position                    velocity          on-face axes  zero              non-zero    equal
LEGS = [("P2D-Y+", p2d, (0.01175, 0.025, 0.025), (5.0, 0.5, 0.0), (1,), [("row 2", R(2))], [("row 3", R(3))], []),
        ("P2D-Y-", p2d, (0.01175, 0.025, 0.025), (5.0, -0.5, 0.0), (1,), [("row 4", R(4))], [("row 2", R(2))], []),
        ("P2D-Y0", p2d, (0.01175, 0.025, 0.025), (5.0, 0.0, 0.0), (1,), [("row 4", R(4))], [("row 2", R(2))],
         [("rows 2 and 3", R(2), R(3))]),
        ("P2D-N", p2d, (0.01125, 0.025, 0.025), (5.0, 0.5, 0.0), (0, 1),
         [("column 4", C(4)), ("row 2", R(2))], [("row 4", R(4))], []),
        ("P2G-Y0", p2g, (0.01175, YG3, 0.025), (5.0, 0.0, 0.0), (1,), [("row 2", R(2))], [("row 4", R(4))], []),
        ("P2G-Y-", p2g, (0.01175, YG3, 0.025), (5.0, -0.5, 0.0), (1,), [("row 4", R(4))], [("row 2", R(2))], []),
        ("P2G-N", p2g, (0.01125, YG3, 0.025), (5.0, 0.0, 0.0), (0, 1),
         [("column 4", C(4)), ("row 2", R(2))], [("row 4", R(4))], []),
        ("P2V-G+", p2v, (0.01175, 0.025, 0.025), (0.0, 0.0, 0.0), (1,), [("row 2", R(2))], [("row 4", R(4))], []),
        ("P2X-Y0", p2x, (0.01175, 0.025, 0.025), (5.0, 0.0, 0.0), (1,),
         [("row 4, columns 6-18", RC(4, 6, 18)), ("row 2, columns 24-60", RC(2, 24, 60))],
         [("row 2, columns 6-18", RC(2, 6, 18)), ("row 4, columns 24-60", RC(4, 24, 60))], []),
        ("A-E0", A, (0.01175, 0.025, 0.025), (5.0, 0.0, 0.0), (1, 2), [("row 4", R(4)), ("layer 4", L(4))],
         [("row 2", R(2)), ("layer 2", L(2))], [("rows 2 and 3", R(2), R(3)), ("layers 2 and 3", L(2), L(3))]),
        ("A-E+-", A, (0.01175, 0.025, 0.025), (5.0, 0.5, -0.5), (1, 2), [("row 2", R(2)), ("layer 4", L(4))],
         [("row 4", R(4)), ("layer 2", L(2))], [])]

for tag, deck, pos, vel, axes, zero, side, equal in LEGS:
    res = {}
    for k in (0, -SHIFT, SHIFT):
        p = tuple(shift(c, k) if ax in axes else c for ax, c in enumerate(pos))
        lab = tag if k == 0 else "%s%+dulp" % (tag, k)
        d = HERE if (tag == "A-E0" and k == 0) else run_leg(lab, deck, p, vel)
        if any(f.startswith("%s:" % lab) for f in fails):
            continue
        res[k] = judge(lab, d, p, zero, side, equal)
    if len(res) == 3:
        n0, f0 = res[0]
        scale = np.abs(f0).max()
        for k in (-SHIFT, SHIFT):
            nk, fk = res[k]
            if nk != n0 or np.abs(fk - f0).max() > F4_TOL * scale:
                fails.append("F4 %s: at %+d ulp %d rows (%d at the face), Fx off by %.3e of the largest |Fx|"
                             % (tag, k, nk, n0, np.abs(fk - f0).max() / scale))
    print("  %s: %s" % (tag, "judged at -%d, 0, +%d ulp" % (SHIFT, SHIFT) if len(res) == 3 else "runs missing"))

# P2R: blown from the wall y = 0 along +y into the gas at rest, a stream comes to rest at y0 + v0 tau (Stokes)
MU = dict(mbc.GAS_VARS)["MIL"]
RHO_P = float(open(os.path.join(HERE, "..", "..", "common", "properties.dat")).read().split("\n")[4].split()[2])
DIAM = float(re.search(r"(?m)^diam\s*=\s*(\S+)", open(os.path.join(HERE, "input.ini")).read()).group(1))
TAU = RHO_P * DIAM ** 2 / (18.0 * MU)
V_REST, DT_REST, SEG = 1e-8, 1e-3, 20                 # the solver's rest speed, rest step, steps per segment
# the +4 ulp legs: right of the face, held by the left dual cell (the lowest index) within the band only, whatever the
# last bits of the centres
for tag, x0 in (("P2R-C9", 0.02125), ("P2R-C5", 0.01125), ("P2R-C9+4ulp", shift(0.02125, SHIFT)),
                ("P2R-C5+4ulp", shift(0.01125, SHIFT))):
    y0, v0 = 1e-7, 1.67
    d = run_leg(tag, p2r, (x0, y0, 0.025), (0.0, v0, 0.0))
    log = open(os.path.join(d, "run_out.txt")).read()
    if "GiB of" in log:
        fails.append("R1 %s: the run stops on the record guard: %s"
                     % (tag, re.search(r"parcel .*? records", log).group(0)))
    ends = datcols.rows(os.path.join(d, "OUTPUT", "outloc-A.dat")) if os.path.exists(
        os.path.join(d, "OUTPUT", "outloc-A.dat")) else []
    if len(ends) != 1:
        fails.append("R2 %s: %d exit records, expected 1" % (tag, len(ends)))
        continue
    e, y_rest = ends[0], y0 + v0 * TAU
    t_rest = TAU * np.log(v0 / V_REST)
    if abs(e["Y"] - y_rest) > 1e-6 or abs(e["X"] - x0) > 1e-6:          # the exit record prints 1e-6 m
        fails.append("R2 %s: the parcel ends at (%.6f, %.6f), the closed form (%.6f, %.6f)" % (tag, e["X"], e["Y"], x0,
                                                                                            y_rest))
    if not t_rest <= e["time"] <= t_rest + 15 * SEG * DT_REST:
        fails.append("R3 %s: the exit record's time %.6e s, expected %.4f to %.4f s (the speed falls to %.0e m/s at "
                     "%.4f s, then %d segments of %g s at most)" % (tag, e["time"], t_rest, t_rest + 15 * SEG * DT_REST,
                                                                 V_REST, t_rest, 15, SEG * DT_REST))
    print("  %s: ends at y %.6f (closed form %.6f), time %.4e s" % (tag, e["Y"], y_rest, e["time"]))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] dual-face-tie: streams on a dual face, edge or node take the dual cell of the face rule (velocity, "
      "gas velocity, closer centre, lowest index), nothing on the other side, no crossing at the injection, the same %d ulp either "
      "side" % SHIFT)

#!/usr/bin/env python3
"""db-gas-interp: at gas order 2 a database stream without a velocity (none of up, vp, wp) and without temp0 takes the
gas velocity and temperature interpolated at its injection point in its dual cell -- the sample the integration takes
there (src/lib/obj_particles.f90 dbInjectionFallback: Lib_Equations interp2ndOrder, sampleGas2D on a one-layer deck)
-- the same whichever dual cell holds a point on a face, an edge or a node.

The case's own run is a control: sym-plane-skate's INPUT (linked: drag-stokes's box, uniform gas 10 m/s along x, 600 K,
no inlet), four streams, first rows at 10, 0, 0 m/s and 600 K. The legs run in OUTPUT/legs/ on decks written by
tools/make_box_case.py (--no-inlet) whose cell values of u, v, w and T are then set linear in the cell centre (the mean
of the cell's eight nodes):
  u = 10 + 200 x + 40 y + 30 z, v = 1 + 20 x - 30 y + 10 z, w = -0.5 + 10 x + 20 y - 40 z (0 on a one-layer deck),
  T = 600 + 1000 x + 500 y + 300 z  [SI]
A trilinear (bilinear) interpolation reproduces a linear field, so the injected state is the field at the point the
interpolation samples (the stream's point; on a one-layer deck its x, y and the centres' z).
  BOX  60 x 5 x 5: streams inside a dual cell, on a dual face (x on a cell centre), on a dual edge (x, y), on a node
  BOXQ BOX's deck and streams with u += 4000 x^2 + 3000 y^2 + 2000 z^2 and T += 20000 x^2 + 10000 y^2 + 8000 z^2 in
       the cells: the injected state is the trilinear interpolation of the eight cell values around the point (the
       dual cell that holds it; on its faces either one), which a neighbouring dual cell's extrapolation misses
  P2D  60 x 5 x 1: inside, on a y face, on a node; at rest the face rule places the face and node streams in the lower
       dual cell (equal centre distances: the lower index), where the interpolation is taken
  P2G  the same with rows 0.8 times the one below: on the y face through row 3's centre and on the node there; at rest
       the face rule places them in the upper dual cell (the closer centre): the other placement
  P2T  P2D's face point twice, with up = 0, wp = 0 and vp = +0.5 and -0.5, no temp0: the face rule places the two in
       the upper and the lower dual cell by their velocity; both take the temperature at the point, interpolated as the
       velocity is
Checks, per stream, on its first trajectory row: I1 u, v, w and T equal the field at the point (P2T: u, v, w the given
velocity) within the F12.6 half-ULP (0.5e-6) plus 1e-9 relative; I0 the control's first rows at 10, 0, 0 m/s and
600 K, the same tolerance. RED, the injection at the first node of the dual cell: every inside, face and edge stream off
by at least 0.12 m/s in u (P2T: its T only) and 0.77 K whichever dual cell holds it; a node stream off unless the
search returns the dual cell whose first node is the node itself, the upper one along every axis (INFO.md).
Usage: check.py (IGLOO_EXE names the executable)
"""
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
TOL_ABS, TOL_REL = 0.5e-6, 1.0e-9
fails = []


def field(x, y, z, planar, quad=False):
    """the gas field [u, v, w, T] at (x, y, z): linear, with quad the quadratic terms in u and T"""
    u = 10.0 + 200.0 * x + 40.0 * y + 30.0 * z
    v = 1.0 + 20.0 * x - 30.0 * y + 10.0 * z
    w = 0.0 if planar else -0.5 + 10.0 * x + 20.0 * y - 40.0 * z
    T = 600.0 + 1000.0 * x + 500.0 * y + 300.0 * z
    if quad:
        u += 4000.0 * x * x + 3000.0 * y * y + 2000.0 * z * z
        T += 20000.0 * x * x + 10000.0 * y * y + 8000.0 * z * z
    return [u, v, w, T]


def trilinear(p, h, quad):
    """the trilinear interpolation at p of the cell-centre values of field (uniform cells h, centres at (n + 1/2) h)"""
    lo, t = [], []
    for a in range(3):
        s = p[a] / h[a] - 0.5
        n = int(s // 1)
        lo.append(n)
        t.append(s - n)
    out = [0.0] * 4
    for c in range(8):
        e = [(c >> a) & 1 for a in range(3)]
        w = 1.0
        for a in range(3):
            w *= t[a] if e[a] else 1.0 - t[a]
        f = field(*[(lo[a] + e[a] + 0.5) * h[a] for a in range(3)], False, quad)
        out = [o + w * v for o, v in zip(out, f)]
    return out


def linearise(path, planar, quad=False):
    """rewrite the cell values of U, V, W, T of a make_box_case solfile (one block, BLOCK packing) as the linear field
    at each cell's centre, every other value kept as written (the node coordinates read as on the unedited deck);
    returns the z of the centres (one-layer decks)"""
    lines = open(path).read().split("\n")
    h = next(i for i, ln in enumerate(lines) if "VARLOCATION" in ln) + 1
    names = re.findall(r'"([^"]+)"', next(ln for ln in lines if "VARIABLES" in ln))
    zl = next(ln for ln in lines if ln.strip().upper().startswith("ZONE"))
    I, J, K = (int(re.search(r"\b%s\s*=\s*(\d+)" % c, zl).group(1)) for c in "IJK")
    toks = [v for ln in lines[h:] for v in ln.split()]
    vals = [float(v) for v in toks]
    nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
    assert len(vals) == 3 * nn + (len(names) - 3) * nc, "solfile layout"
    X, Y, Z = vals[0:nn], vals[nn:2 * nn], vals[2 * nn:3 * nn]
    off = {n: 3 * nn + (names.index(n) - 3) * nc for n in ("U", "V", "W", "T")}
    zc = None
    for k in range(K - 1):
        for j in range(J - 1):
            for i in range(I - 1):
                ids = [(i + a) + I * ((j + b) + J * (k + c)) for c in (0, 1) for b in (0, 1) for a in (0, 1)]
                cx = sum(X[q] for q in ids) / 8.0
                cy = sum(Y[q] for q in ids) / 8.0
                cz = sum(Z[q] for q in ids) / 8.0
                zc = cz
                f = field(cx, cy, cz, planar, quad)
                c = i + (I - 1) * (j + (J - 1) * k)
                for n, v in zip(("U", "V", "W", "T"), f):
                    toks[off[n] + c] = "%.17e" % v
    with open(path, "w") as o:
        o.write("\n".join(lines[:h]) + "\n" + "\n".join(toks) + "\n")
    return zc


def deck(name, extra, planar, quad=False):
    d = os.path.join(HERE, "OUTPUT", "decks", name)
    os.makedirs(d, exist_ok=True)
    subprocess.run([sys.executable, os.path.join(TOOLS, "make_box_case.py"), d, "--no-inlet"] + extra, check=True,
                   stdout=subprocess.DEVNULL)
    for f in ("phase.txt", "properties.dat"):
        if not os.path.lexists(os.path.join(d, f)):
            os.symlink(os.path.join("..", "..", "..", "..", "..", "common", f), os.path.join(d, f))
    return d, linearise(os.path.join(d, "solfile.tec"), planar, quad)


def run(tag, d, pts, extra=None):
    """this case's input.ini with the streams at pts (one run) and the [IGLOO-BC] lines extra, on deck d, in
    OUTPUT/legs/<tag>/"""
    r = os.path.join(HERE, "OUTPUT", "legs", tag)
    shutil.rmtree(r, ignore_errors=True)
    os.makedirs(os.path.join(r, "OUTPUT"))
    os.symlink(d, os.path.join(r, "INPUT"))
    ini = open(os.path.join(HERE, "input.ini")).read()
    for key, ax in (("x", 0), ("y", 1), ("z", 2)):
        ini, n = re.subn(r"(?m)^%s\s*=.*$" % key, "%-4s = %s" % (key, " ".join(repr(p[ax]) for p in pts)), ini)
        assert n == 1, key
    if extra:
        ini, n = re.subn(r"(?m)^(mdot\s*=.*)$", lambda m: m.group(1) + "\n" + "\n".join(extra), ini)
        assert n == 1, "mdot"
    open(os.path.join(r, "input.ini"), "w").write(ini)
    with open(os.path.join(r, "run_out.txt"), "w") as o, open(os.path.join(r, "run_err.txt"), "w") as e:
        rc = subprocess.run([IGLOO], cwd=r, stdout=o, stderr=e).returncode
    if rc != 0:
        fails.append("%s: the run exited %d" % (tag, rc))
    return r


def judge(tag, r, pts, labels, want):
    try:
        zs = datcols.parcel_zones(os.path.join(r, "OUTPUT", "trajectories-A.dat"))
    except (OSError, ValueError) as err:
        fails.append("%s: %s" % (tag, err))
        return
    first = {z["id"]: z["rows"][0] for z in zs if z["rows"]}
    if sorted(first) != list(range(1, len(pts) + 1)):
        fails.append("%s: trajectory zones of parcels %s, expected 1-%d" % (tag, sorted(first), len(pts)))
        return
    for s, (p, lab, w) in enumerate(zip(pts, labels, want), start=1):
        got = [first[s][c] for c in ("U", "V", "W", "T")]
        off = [abs(a - b) - (TOL_ABS + TOL_REL * abs(b)) for a, b in zip(got, w)]
        line = "%s %-6s (%.6f, %.6f, %.6f): u v w T %s against %s" % (
            tag, lab, p[0], p[1], p[2], " ".join("%.6f" % g for g in got), " ".join("%.6f" % g for g in w))
        if max(off) > 0:
            fails.append("I1 " + line)
        else:
            print("  I1 " + line + "  PASS")


# I0, the control: this directory's own run on the uniform gas
CTRL = [(0.01175, 0.0277, 0.0293), (0.01125, 0.0277, 0.0293), (0.01125, 0.025, 0.0293), (0.01125, 0.025, 0.025)]
judge("I0", HERE, CTRL, ["IN", "FACE", "EDGE", "NODE"], [[10.0, 0.0, 0.0, 600.0]] * 4)

dx, dy = mbc.LX / mbc.NX, mbc.LY / mbc.NY
cx5, cy3 = 4.5 * dx, 2.5 * dy                    # the centre of column 5, of row 3 (and of layer 3: LZ = LY, NZ = NY)
box, _ = deck("box", [], False)
pts = [(cx5 + 0.31 * dx, cy3 + 0.27 * dy, cy3 + 0.43 * dy), (cx5, cy3 + 0.27 * dy, cy3 + 0.43 * dy),
       (cx5, cy3, cy3 + 0.43 * dy), (cx5, cy3, cy3)]
judge("BOX", run("box", box, pts), pts, ["IN", "FACE", "EDGE", "NODE"], [field(*p, False) for p in pts])
boxq, _ = deck("boxq", [], False, True)
H3 = (dx, dy, mbc.LZ / mbc.NZ)
judge("BOXQ", run("boxq", boxq, pts), pts, ["IN", "FACE", "EDGE", "NODE"], [trilinear(p, H3, True) for p in pts])

p2d, z2 = deck("p2d", ["--nz", "1"], True)
pts = [(cx5 + 0.31 * dx, cy3 + 0.27 * dy, 0.025), (cx5 + 0.31 * dx, cy3, 0.025), (cx5, cy3, 0.025)]
judge("P2D", run("p2d", p2d, pts), pts, ["IN", "FACE", "NODE"], [field(p[0], p[1], z2, True) for p in pts])

p2g, zg = deck("p2g", ["--nz", "1", "--ygrade", "0.8"], True)
yg3 = (mbc.node_y(2, 5, 0.8, None) + mbc.node_y(3, 5, 0.8, None)) / 2.0
pts = [(cx5 + 0.31 * dx, yg3, 0.025), (cx5, yg3, 0.025)]
judge("P2G", run("p2g", p2g, pts), pts, ["FACE", "NODE"], [field(p[0], p[1], zg, True) for p in pts])

pt = (cx5 + 0.31 * dx, cy3, 0.025)
pts = [pt, pt]
want = [[0.0, vp, 0.0, field(pt[0], pt[1], z2, True)[3]] for vp in (0.5, -0.5)]
judge("P2T", run("p2t", p2d, pts, ["up   = 0.0", "vp   = 0.5 -0.5", "wp   = 0.0"]), pts, ["FACE+", "FACE-"], want)

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] db-gas-interp: database streams take the gas interpolated at their point, inside a dual cell and on its "
      "faces, edges and nodes, in either dual cell of a face")

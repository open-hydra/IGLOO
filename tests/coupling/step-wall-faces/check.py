#!/usr/bin/env python3
"""step-wall-faces: time-accurate wall impacts on the faces of more than one block, on a side face, in 2-D, stepdrive out.

INPUT: x[0,0.15] y[0,0.05] z[0,0.05] in two blocks joined at x = 0.075 (8 x 5 x 5 cells each), block 2 rotated 180
degrees about y; block 1's face 3 (y = 0) and block 2's face 1 (x = 0.15) coded 301, every other face 400. pop.txt:
two parcels hit block 1's y = 0 face (A at 83 degrees, B at 7), two block 2's x = 0.15 face (one after crossing from
block 1), one leaves through block 2's y = 0 face (400: no impact). INPUT-2d: a planar one-layer box (15 x 5 x 1,
layer 0.05 m thick), face x = 0.15 coded 301; pop-2d.txt: two parcels hit it. [IGLOO-Erosion]: ../step-wall's. One
stage, dt 1e-4, 20 steps, the run's last write after step 20 (one window). The wall cells are located from the wall
file's own nodes, so no face-index convention enters the oracle.
  F1  3-D: zones B1F3 and B2F1 only; per zone cell, g-<mat>, g-ero and rdot = the straight lines of pop.txt (impact
      step, crossing point, the angle from the face's own normal) through erosion/wall-laws's laws, over the cell's
      area and the window; 0 in the cells no parcel reaches (1e-12 relative); the cell areas 9.375e-5 m^2 (B1F3)
      and 1e-4 m^2 (B2F1) (1e-12 relative)
  F2  3-D: per zone cell, g-<mat> x area x duration = the sum of M of the binary exit records with bc 301 located in
      that cell; every such record lies in a wall cell (1e-13 relative)
  F3  2-D (OUTPUT/planar/): zone B1F2 only, its cells 1e-2 x 5e-2 m^2; F1's oracle and F2's sums on pop-2d.txt
  F4  3-D, 10 steps, its population (version 4, two wall faces) rewritten with its first face twice and without the
      second: the continuation is refused ('names a wall face twice', exit 1)

Usage: check.py <stepdrive> [--no-run]   (--no-run: judge the directories already in OUTPUT/)
"""
import math
import os
import shutil
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import igloo_particles as ipf  # noqa: E402
import step_tools as st  # noqa: E402
import ta_outputs as ta  # noqa: E402
import walltec  # noqa: E402

DT, NSTEP = 1.0e-4, 20
LX, LY, LZ, XSPLIT = 0.15, 0.05, 0.05, 0.075
MATS, RHO = ["A", "B"], {"A": 2950.0, "B": 1000.0}
#: per deck: {face plane: zone title or None (a 400 exit)}; a plane is (axis, value, x-range of the wall part)
DECKS = {
    "3d": [((0, 0.0), None), ((0, LX), "B2F1"), ((1, 0.0), lambda p: "B1F3" if p[0] < XSPLIT else None),
           ((1, LY), None), ((2, 0.0), None), ((2, LZ), None)],
    "2d": [((0, 0.0), None), ((0, LX), "B1F2"), ((1, 0.0), None), ((1, LY), None)],
}
AREAS = {"3d": {"B1F3": LX / 16 * 0.01, "B2F1": 0.01 * 0.01}, "2d": {"B1F2": 0.01 * LZ}}


def leg(drv, tag, fails, args=None, keep=(), expect_rc=0):
    for f in os.listdir("OUTPUT"):
        if os.path.isfile(os.path.join("OUTPUT", f)) and f not in keep:
            os.remove(os.path.join("OUTPUT", f))
    args = args or ["out", 1, DT, NSTEP, NSTEP, "number", 1, 0, 0, "OUTPUT/end.bin"]
    rc = st.run(drv, args, tag, threads=1, expect_rc=expect_rc, fails=fails)[0]
    open(os.path.join("OUTPUT", tag + ".rc"), "w").write("%d\n" % rc)
    dst = os.path.join("OUTPUT", tag)
    os.makedirs(dst, exist_ok=True)
    for f in os.listdir("OUTPUT"):
        if os.path.isfile(os.path.join("OUTPUT", f)):
            shutil.move(os.path.join("OUTPUT", f), os.path.join(dst, f))


def planar(drv, fails):
    """F3's run: the case's input.ini on INPUT-2d and pop-2d.txt, in OUTPUT/planar/."""
    d = os.path.join("OUTPUT", "planar")
    os.makedirs(os.path.join(d, "OUTPUT"), exist_ok=True)
    shutil.copy(os.path.join(HERE, "input.ini"), os.path.join(d, "input.ini"))
    for f, src in (("INPUT", "INPUT-2d"), ("pop.txt", "pop-2d.txt")):
        if not os.path.lexists(os.path.join(d, f)):
            os.symlink(os.path.join(HERE, src), os.path.join(d, f))
    here = os.getcwd()
    os.chdir(d)
    leg(drv, "F3", fails)
    os.chdir(here)


def duplicate_face(src, dst):
    """A population file whose wall window lists its first face twice and not its second (its record section kept)."""
    b = open(src, "rb").read()
    w = st.decode_window(src)
    rec = st.decode_pop(src, records=True)[3]
    end = rec["off"] if rec else len(b)
    sizes = [24 + 16 * len(f["acc"]) for f in w["faces"]]
    o = end - 28 - sum(sizes)
    first = b[o + 28:o + 28 + sizes[0]]
    open(dst, "wb").write(b[:o + 24] + struct.pack("<i", 2) + first + first + b[end:])


def cells(zone):
    """Per cell of a wall zone (i fastest): (lo, hi) corners from its nodes, its plane axis and its area."""
    dims = [zone["I"], zone["J"], zone["K"]]
    axis = dims.index(1)
    nc = [max(n - 1, 1) for n in dims]
    xyz = [zone["nodes"][c] for c in ("x", "y", "z")]
    out = []
    for ck in range(nc[2]):
        for cj in range(nc[1]):
            for ci in range(nc[0]):
                pts = []
                for dk in ((0, 1) if dims[2] > 1 else (0,)):
                    for dj in ((0, 1) if dims[1] > 1 else (0,)):
                        for di in ((0, 1) if dims[0] > 1 else (0,)):
                            n = (ci + di) + dims[0] * ((cj + dj) + dims[1] * (ck + dk))
                            pts.append([xyz[a][n] for a in range(3)])
                lo = [min(p[a] for p in pts) for a in range(3)]
                hi = [max(p[a] for p in pts) for a in range(3)]
                ext = [hi[a] - lo[a] for a in range(3) if a != axis]
                out.append(dict(lo=lo, hi=hi, axis=axis, area=ext[0] * ext[1]))
    return out


def locate(zones, p):
    """(zone title, cell index) of the wall cell holding point p on its face, or None."""
    for title, cs in zones.items():
        for c, cell in enumerate(cs):
            a = cell["axis"]
            if abs(p[a] - cell["lo"][a]) > 1.0e-9:
                break
            if all(cell["lo"][b] <= p[b] <= cell["hi"][b] for b in range(3) if b != a):
                return title, c
    return None


def impacts(parcels, deck):
    """Per parcel of a straight-line population: (zone title, crossing point, unit normal axis) of a wall impact
    within NSTEP steps, else None."""
    out = []
    for p in parcels:
        best = None
        for (a, val), wall in DECKS[deck]:
            if p["v"][a] == 0.0:
                continue
            t = (val - p["x"][a]) / p["v"][a]
            if t > 0.0 and (best is None or t < best[0]):
                best = (t, a, wall)
        t, a, wall = best
        x = [p["x"][b] + p["v"][b] * t for b in range(3)]
        if callable(wall):
            wall = wall(x)
        out.append((wall, x, a) if wall is not None and int(t / DT) + 1 <= NSTEP else None)
    return out


def judge(d, deck, pop, fails, label):
    z = os.path.join(d, "wall.tec")
    if not os.path.isfile(z):
        fails.append("%s: no wall.tec" % label)
        return
    zs = {zz["title"]: zz for zz in walltec.read(z)["zones"]}
    if sorted(zs) != sorted(AREAS[deck]):
        fails.append("%s wall.tec: zones %r, expected %r" % (label, sorted(zs), sorted(AREAS[deck])))
        return
    geo = {t: cells(zz) for t, zz in zs.items()}
    for t, cs in geo.items():
        for c, cell in enumerate(cs):
            if abs(cell["area"] - AREAS[deck][t]) > 1.0e-12 * AREAS[deck][t]:
                fails.append("%s %s cell %d: area %r, expected %r" % (label, t, c, cell["area"], AREAS[deck][t]))
    models, oka, ng, rhow = ta.erosion_constants(os.path.join(HERE, "input.ini"))
    span = ta.window_span(DT, NSTEP)
    parcels = ta.read_pop(pop)
    exp = {}
    for p, hit in zip(parcels, impacts(parcels, deck)):
        if hit is None:
            continue
        title, x, a = hit
        where = locate({title: geo[title]}, x)
        if where is None:
            fails.append("%s: the impact of %s %d/%d at %r lies in no cell of %s" % (label, p["mat"], p["g"], p["ID"],
                                                                                   x, title))
            continue
        vm = math.sqrt(sum(c * c for c in p["v"]))
        al = math.asin(min(1.0, abs(p["v"][a]) / vm))
        M = ta.parcel_mass(p, RHO)
        E = ta.erosion_ratio(models[MATS.index(p["mat"])], vm, al, p["d"], oka, ng, rhow)
        e = exp.setdefault(where, {"M": {m: 0.0 for m in MATS}, "ME": 0.0})
        e["M"][p["mat"]] += M
        e["ME"] += M * E
    nrec = 0
    got = {}
    for m in MATS:
        path = os.path.join(d, "outloc-%s.bin" % m)
        rows = ipf.read(path)[1] if os.path.isfile(path) else []
        for r in rows:
            if int(r["bc"]) != 301:
                continue
            nrec += 1
            where = locate(geo, [float(r["X"]), float(r["Y"]), float(r["Z"])])
            if where is None:
                fails.append("%s (F2) the bc-301 exit record of %s ID %d at (%r, %r, %r) lies in no wall cell"
                             % (label, m, int(r["ID"]), float(r["X"]), float(r["Y"]), float(r["Z"])))
                continue
            got.setdefault(where, {mm: 0.0 for mm in MATS})[m] += float(r["M"])
    print("  %s: zones %s, %d impact(s) expected in %d cell(s), %d bc-301 exit records" % (
        label, ", ".join(sorted(zs)), sum(1 for h in impacts(parcels, deck) if h), len(exp), nrec))
    for t, zz in zs.items():
        for c, cell in enumerate(geo[t]):
            e = exp.get((t, c))
            for k, name in enumerate(["g-" + m for m in MATS] + ["g-ero", "rdot"]):
                v = zz["cells"][name][c]
                if e is None:
                    w = 0.0
                elif k < len(MATS):
                    w = e["M"][MATS[k]] / (cell["area"] * span)
                else:
                    w = e["ME"] / (cell["area"] * span) / (rhow if name == "rdot" else 1.0)
                if (w == 0.0 and v != 0.0) or abs(v - w) > 1.0e-12 * abs(w):
                    fails.append("%s (F1) %s cell %d %s: %r, expected %r" % (label, t, c, name, v, w))
            for m in MATS:
                v = zz["cells"]["g-" + m][c] * cell["area"] * span
                w = got.get((t, c), {}).get(m, 0.0)
                if (w == 0.0 and v != 0.0) or abs(v - w) > 1.0e-13 * abs(w):
                    fails.append("%s (F2) %s cell %d %s: g x area x duration %r, exit records %r" % (label, t, c, m,
                                                                                                    v, w))


def main():
    fails = []
    drv = sys.argv[1]
    if "--no-run" not in sys.argv:
        leg(drv, "F1", fails)
        planar(drv, fails)
        leg(drv, "F4a", fails, ["out", 1, DT, 10, NSTEP, "number", 0, 0, 0, "OUTPUT/p10.bin"])
        duplicate_face(os.path.join("OUTPUT", "F4a", "p10.bin"), os.path.join("OUTPUT", "p10dup.bin"))
        leg(drv, "F4", fails, ["out", 1, DT, 1, NSTEP, "number", 0, 10, 0, "OUTPUT/x.bin", "OUTPUT/p10dup.bin"],
            keep=("p10dup.bin",), expect_rc=None)
    judge(os.path.join("OUTPUT", "F1"), "3d", os.path.join(HERE, "pop.txt"), fails, "F1")
    judge(os.path.join("OUTPUT", "planar", "OUTPUT", "F3"), "2d", os.path.join(HERE, "pop-2d.txt"), fails, "F3")
    w = st.decode_window(os.path.join("OUTPUT", "F4a", "p10.bin"))
    faces = [(f["block"], f["face"]) for f in w["faces"]] if w else None
    p4 = os.path.join("OUTPUT", "F4", "F4.out")
    out4 = open(p4).read() if os.path.isfile(p4) else ""
    rc4 = int(open(os.path.join("OUTPUT", "F4", "F4.rc")).read()) if os.path.isfile(p4) else None
    print("  F4 the window's faces %r; a file naming %r twice: exit %r, refusal %s" % (
        faces, faces[0] if faces else None, rc4, "names a wall face twice" in out4))
    if faces != [(1, 3), (2, 1)]:
        fails.append("F4 p10.bin: wall faces %r, expected [(1, 3), (2, 1)]" % faces)
    if rc4 != 1 or "names a wall face twice" not in out4:
        fails.append("F4 a window naming one face twice: exit %r, refusal %s (expected exit 1 and the refusal)"
                     % (rc4, "names a wall face twice" in out4))
    if fails:
        for f in fails[:40]:
            print("[FAIL] " + f)
        print("[FAIL] %d failures" % len(fails))
        sys.exit(1)
    print("[PASS] step-wall-faces: wall impacts booked on the face and block they cross, side face and 2-D areas")


main()

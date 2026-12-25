#!/usr/bin/env python3
"""step-wall-mirror: the wall impact of a parcel that crossed one or two symmetry planes earlier in the same
time-accurate step, stepdrive impact (one step; the IMPACT lines: exit code and cell, position, impact velocity).

Decks (tools/make_box_case.py, built in OUTPUT/): x[0,0.15] y[0,0.05] z[0,0.05], 3 x 2 x 2 cells, face x = 0.15 a
wall (301), face y = 0 a symmetry plane (300; deck "plane"), and face z = 0 too (deck "corner"); gas at rest along
y and z (u_g = 2 m/s along x), so a plane's mirror image of a trajectory is a trajectory. [IGLOO-Erosion]:
../step-wall's.
  M1  NoDrag, 1 stage, dt 1e-3 (pop-plane.txt, pop-corner.txt): per parcel the exit code 301, the wall cell, the impact
      position and velocity against the straight line folded by the planes it crosses (1e-10 m; 1e-12 of |v|), and the
      angle from the face; legs: no plane, one plane (A, B), two planes (A and B y = 0 first, A z = 0 first)
  M2  NoDrag: wall.tec per cell g-<mat> and g-ero against M and M E at M1's closed form (Oka for A, Neilson-Gilchrist
      for B), over the step (1e-12 relative); 0 in every other cell
  M3  Stokes, 3 stages, dt 2.5e-3 (dt/tau 0.31; pop-stokes.txt, deck "corner"): a parcel that crosses one plane and one
      that crosses two against a twin started at their unfolded image translated into the box, which crosses none:
      the same impact velocity (1e-10 of |v|) and position (1e-10 m) up to the translation
  M4  Stokes: every impact velocity against the exact relaxation at the exact crossing, within twice the leading term of
      the chord's interpolation error, |v0 - u_g| h^2 th (1 - th)/2 |u_gx/v0x| (h = dt/tau, th = t_c/dt: the
      exponential's time interpolation less the chord fraction's shift from the time fraction; second order in dt);
      the step's end velocity misses it by about (1 - th) h |v0 - u_g|, first order
  M5  three planes (decks tri-*: y = 0, y = LY and z = 0 planes, x = LX a wall 301, an outlet 400 or a 201 pair with
      x = 0), one stage, dt 1e-3, Stokes but E1b: after the third plane the walk goes on once more; an exit there: one
      IMPACT line and one exit record, the code, the face cell (either cell on the line between two), the point (3
      1e-12 m / cos(alpha)) and alpha (3 1e-12 m over the last chord's length: each restart 1e-12 m inside a plane
      moves the chord's start off the folded line by 1e-12 m at most), Af and |u_p| (1e-12 relative), the impact
      velocity, linear along the folded chord (1e-12 of |v|); no 'no cell holds' warning
  M6  M5's wall exits: wall.tec, the booked cell's g-<mat> and g-ero against M and M E/(Af dt) at M5's closed form
      (1e-12 relative), 0 elsewhere
  M7  kept after three planes (a 201 face after the third, or before it): the end and its velocity, folded and moved by
      the period (1e-12 m, 1e-12 of |v|), no warning
  M8  a fourth plane: lost, one exit record bc 0 at the image after the fourth plane (1e-12 m), no IMPACT line, the
      step's warning count 1
  M9  a start on a plane moving out, then an exit: on the plane deck rotated off the axes, 3e-14 m past it (R, NoDrag
      and Stokes), on it unrotated 1e-16 m and 0.98 of the cell's containment band past y = 0 (S1, S2) and, scaled by
      100, half its cells' band (3.1e-12 m, beyond the set-back) past it (S3), chords beside the edge y = z = 0 3e-14 m
      on the side where the second plane is met at the start (E1c on tri-wall, C2 on corner), the chord through the
      edge of two planes at 60 degrees, then the wall (C60, deck c60, closed form: the reflection about the line at
      120 degrees); M5's assertions, the point and alpha bounds with each plane's start past it by at most the
      clamp's tolerance (the larger of the cells' band and 1e-12 m with the coordinates' rounding) besides the
      1e-12 m restart

Usage: check.py <stepdrive>
"""
import math
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import igloo_particles as ipf  # noqa: E402
import step_tools as st  # noqa: E402
import ta_outputs as ta  # noqa: E402
import walltec  # noqa: E402

LX, LY, LZ, NX, NY, NZ = 0.15, 0.05, 0.05, 3, 2, 2
UG, MU = 2.0, 1.8e-5
assert UG != 0.0, "the Stokes impact bound is proportional to |u_gx/v0x|: it needs a gas moving along x (UG != 0)"
MATS, RHO = ["A", "B"], {"A": 2950.0, "B": 1000.0}
RUNS = {"nodrag-plane": ("plane", "NoDrag", 1, 1.0e-3, "pop-plane.txt"),
        "nodrag-corner": ("corner", "NoDrag", 1, 1.0e-3, "pop-corner.txt"),
        "stokes": ("corner", "Stokes", 3, 2.5e-3, "pop-stokes.txt")}
#: Stokes twins: (parcel, twin, axes the parcel's planes fold)
TWINS = [(2, 3, (1,)), (4, 5, (1, 2))]
fails = []


def deck(name, corner):
    d = os.path.join(HERE, "OUTPUT", "deck-" + name)
    subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), d, "--no-inlet",
                    "--outlet-code", "301", "--sym-face", "3", "--nx", str(NX), "--ny", str(NY), "--nz", str(NZ),
                    "--ug", repr(UG)], check=True, stdout=subprocess.DEVNULL)
    if corner:
        rows = open(os.path.join(d, "bc.txt")).read().split("\n")
        n = 0
        for i, r in enumerate(rows):
            w = r.split()
            if len(w) == 6 and w[0] == "1" and w[1] == "5" and w[5] == "400":
                rows[i] = r[:r.rindex("400")] + "300"
                n += 1
        assert n == NX * NY, n
        open(os.path.join(d, "bc.txt"), "w").write("\n".join(rows))
    for f, src in (("phase.txt", "../step-wall-faces/INPUT/phase.txt"),
                   ("properties.dat", "../../infrastructure/two-mat/INPUT/properties.dat")):
        os.symlink(os.path.join("..", "..", src), os.path.join(d, f))
    return d


def run(drv, tag):
    dk, law, n, dt, pop = RUNS[tag]
    d = os.path.join(HERE, "OUTPUT", tag)
    os.makedirs(os.path.join(d, "OUTPUT"))
    ini = open(os.path.join(HERE, "input.ini")).read()
    assert ini.count("drag          = NoDrag") == 1
    open(os.path.join(d, "input.ini"), "w").write(ini.replace("drag          = NoDrag", "drag          = " + law))
    os.symlink(os.path.join(HERE, pop), os.path.join(d, "pop.txt"))
    os.symlink(os.path.join("..", "deck-" + dk), os.path.join(d, "INPUT"))
    here = os.getcwd()
    os.chdir(d)
    rc, out, err, log = st.run(drv, ["impact", n, dt, 1, "OUTPUT/end.bin"], "impact", fails=fails)
    os.chdir(here)
    imp = {}
    for ln in log:
        w = ln.split()
        if w and w[0] == "IMPACT":
            m, g, slot, pid, code, b, f, i, j = (int(x) for x in w[1:10])
            r = [float(x) for x in w[10:16]]
            imp[(MATS[m - 1], g, pid)] = dict(code=code, cell=(b, f, i, j), x=r[0:3], v=r[3:6])
    return d, imp


def tau(p):
    return RHO[p["mat"]] * p["d"] ** 2 / (18.0 * MU)


def exact(p, law, dt, planes):
    """(t_c, position, velocity) of the impact on x = LX, the trajectory folded by the planes it crosses (y = 0;
    z = 0 too on the corner deck); None without an impact within dt."""
    ug = [UG, 0.0, 0.0]
    if law == "NoDrag":
        t = (LX - p["x"][0]) / p["v"][0]
        x = [p["x"][k] + p["v"][k] * t for k in range(3)]
        v = list(p["v"])
    else:
        T = tau(p)

        def xa(k, t):
            return p["x"][k] + ug[k] * t + (p["v"][k] - ug[k]) * T * (1.0 - math.exp(-t / T))
        lo, hi = 0.0, dt
        if xa(0, hi) < LX:
            return None
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if xa(0, mid) < LX else (lo, mid)
        t = 0.5 * (lo + hi)
        x = [xa(k, t) for k in range(3)]
        v = [ug[k] + (p["v"][k] - ug[k]) * math.exp(-t / T) for k in range(3)]
    if t > dt:
        return None
    for a in planes:
        if x[a] < 0.0:
            x[a], v[a] = -x[a], -v[a]
    return t, x, v


def wall_cell(x):
    return (1, 2, min(int(x[1] / (LY / NY)) + 1, NY), min(int(x[2] / (LZ / NZ)) + 1, NZ))


def angle(v):
    """the impact angle from the face x = LX [deg]"""
    return math.degrees(math.asin(min(1.0, abs(v[0]) / math.sqrt(sum(c * c for c in v)))))


def judge_nodrag(tag, d, imp, models, oka, ng, rhow):
    dk, law, n, dt, pop = RUNS[tag]
    planes = (1,) if dk == "plane" else (1, 2)
    parcels = ta.read_pop(os.path.join(HERE, pop))
    exp = {}
    for p in parcels:
        key = (p["mat"], p["g"], p["ID"])
        ex = exact(p, law, dt, planes)
        got = imp.get(key)
        crossed = [a for a in planes if p["x"][a] + p["v"][a] * ex[0] < 0.0]
        label = "%s %s/%d/%d (%d plane%s)" % (tag, p["mat"], p["g"], p["ID"], len(crossed),
                                              "" if len(crossed) == 1 else "s")
        if got is None:
            fails.append("M1 %s: no impact recorded" % label)
            continue
        t, x, v = ex
        vm = math.sqrt(sum(c * c for c in v))
        ex_ = max(abs(got["x"][k] - x[k]) for k in range(3))
        ev = max(abs(got["v"][k] - v[k]) for k in range(3)) / vm
        print("  %s: impact (%.6f, %.6f, %.6f) v (%.4f, %.4f, %.4f), angle %.4f deg; exact (%.6f, %.6f, %.6f) "
              "v (%.4f, %.4f, %.4f), %.4f deg; off %.1e m, %.1e of |v|" % (
                  label, *got["x"], *got["v"], angle(got["v"]), *x, *v, angle(v), ex_, ev))
        if got["code"] != 301 or tuple(got["cell"]) != wall_cell(x):
            fails.append("M1 %s: exit code %d cell %r, expected 301 %r" % (label, got["code"], got["cell"],
                                                                           wall_cell(x)))
        if not (ex_ <= 1.0e-10 and ev <= 1.0e-12):
            fails.append("M1 %s: impact off the closed form by %.3e m and %.3e of |v|" % (label, ex_, ev))
        M = ta.parcel_mass(p, RHO)
        E = ta.erosion_ratio(models[MATS.index(p["mat"])], vm, math.radians(angle(v)), p["d"], oka, ng, rhow)
        e = exp.setdefault((x[1], x[2]), {"A": 0.0, "B": 0.0, "ME": 0.0})
        e[p["mat"]] += M
        e["ME"] += M * E
    zs = {z["title"]: z for z in walltec.read(os.path.join(d, "OUTPUT", "wall.tec"))["zones"]}
    if sorted(zs) != ["B1F2"]:
        fails.append("M2 %s wall.tec: zones %r, expected ['B1F2']" % (tag, sorted(zs)))
        return
    z = zs["B1F2"]
    worst = 0.0
    for c, (lo, hi) in enumerate(cells(z)):
        area = (hi[1] - lo[1]) * (hi[2] - lo[2])
        e = {k: sum(v[k] for jk, v in exp.items() if lo[1] < jk[0] < hi[1] and lo[2] < jk[1] < hi[2])
             for k in ("A", "B", "ME")}
        for name, w in (("g-A", e["A"]), ("g-B", e["B"]), ("g-ero", e["ME"])):
            w /= area * dt
            got = z["cells"][name][c]
            if w != 0.0:
                worst = max(worst, abs(got - w) / abs(w))
            if (w == 0.0 and got != 0.0) or abs(got - w) > 1.0e-12 * abs(w):
                fails.append("M2 %s cell %d (y %.4f..%.4f, z %.4f..%.4f) %s: %r, expected %r" % (
                    tag, c, lo[1], hi[1], lo[2], hi[2], name, got, w))
    print("  %s wall.tec: %d impact(s), g and g-ero against the closed form within %.1e" % (tag, len(exp), worst))


def cells(zone):
    """Per cell of a wall zone on x = LX (j fastest): its (lo, hi) corners from the zone's nodes."""
    nj, nk = zone["J"], zone["K"]
    y, zz = zone["nodes"]["y"], zone["nodes"]["z"]
    out = []
    for k in range(nk - 1):
        for j in range(nj - 1):
            ns = [j + dj + nj * (k + dk) for dj in (0, 1) for dk in (0, 1)]
            out.append(([LX, min(y[n] for n in ns), min(zz[n] for n in ns)],
                        [LX, max(y[n] for n in ns), max(zz[n] for n in ns)]))
    return out


def judge_stokes(imp):
    dk, law, n, dt, pop = RUNS["stokes"]
    parcels = ta.read_pop(os.path.join(HERE, pop))
    for p in parcels:
        key = (p["mat"], p["g"], p["ID"])
        got = imp.get(key)
        ex = exact(p, law, dt, (1, 2))
        if got is None or ex is None:
            fails.append("M4 stokes %s/%d/%d: impact %s, closed form %s" % (*key, got, ex))
            continue
        t, x, v = ex
        T = tau(p)
        slip = math.sqrt((p["v"][0] - UG) ** 2 + p["v"][1] ** 2 + p["v"][2] ** 2)
        h, th = dt / T, t / dt
        lead = slip * h * h * th * (1.0 - th) / 2.0 * abs(UG / p["v"][0])
        bound = 2.0 * lead
        err = math.sqrt(sum((got["v"][k] - v[k]) ** 2 for k in range(3)))
        endv = (1.0 - th) * h * slip
        print("  stokes %s/%d/%d: t_c/dt %.3f, impact v (%.4f, %.4f, %.4f), exact (%.4f, %.4f, %.4f): off %.3e m/s, "
              "%.3f of the bound %.3e (twice the leading term; the end velocity's order %.3e); angle %.4f against %.4f "
              "deg" % (*key, th, *got["v"], *v, err, err / bound, bound, endv, angle(got["v"]), angle(v)))
        if not err <= bound:
            fails.append("M4 stokes %s/%d/%d: impact velocity off the exact one by %.3e m/s > %.3e" % (*key, err,
                                                                                                    bound))
    for ip, it, axes in TWINS:
        P, Q = parcels[ip - 1], parcels[it - 1]
        a, b = imp.get((P["mat"], P["g"], P["ID"])), imp.get((Q["mat"], Q["g"], Q["ID"]))
        if a is None or b is None:
            fails.append("M3 stokes parcel %d or twin %d: no impact" % (ip, it))
            continue
        shift = [Q["x"][k] + (P["x"][k] if k in axes else -P["x"][k]) for k in range(3)]
        vm = math.sqrt(sum(c * c for c in b["v"]))
        ev = max(abs(a["v"][k] - b["v"][k]) for k in range(3)) / vm
        ex_ = max(abs(a["x"][k] + shift[k] - b["x"][k]) for k in range(3))
        print("  stokes parcel %d (%d plane%s) against its twin %d: velocity %.1e of |v|, position %.1e m"
              % (ip, len(axes), "" if len(axes) == 1 else "s", it, ev, ex_))
        if not (ev <= 1.0e-10 and ex_ <= 1.0e-10):
            fails.append("M3 stokes parcel %d against twin %d: velocity %.3e of |v|, position %.3e m" % (ip, it, ev,
                                                                                                     ex_))


# Three planes: y = 0, y = LY and z = 0 planes (300), z = LZ and x = 0 outlets (400), x = LX a wall 301 (tri-wall), an
# outlet 400 (tri-out), or a 201 pair with x = 0 (tri-per). One stage: the chord exact, x1 = x0 + dt v0, v1 = v0 +
# dt (u_g - v0)/tau, the velocity linear along it.
TRI = {"tri-wall": {1: 400, 2: 301}, "tri-out": {1: 400, 2: 400}, "tri-per": {1: 201, 2: 201}}
DT3, T3, N3 = 1.0e-3, 600.0, 1000.0
FACES = {1: ((-1.0, 0.0, 0.0), 0.0), 2: ((1.0, 0.0, 0.0), LX), 3: ((0.0, -1.0, 0.0), 0.0), 4: ((0.0, 1.0, 0.0), LY),
         5: ((0.0, 0.0, -1.0), 0.0), 6: ((0.0, 0.0, 1.0), LZ)}
AREA = {1: LY * LZ / (NY * NZ), 2: LY * LZ / (NY * NZ), 3: LX * LZ / (NX * NZ), 4: LX * LZ / (NX * NZ),
        5: LX * LY / (NX * NY), 6: LX * LY / (NX * NY)}
# (leg, deck, drag, material, d, x0, v0, outcome): a, the exit after three planes; b without drag; d (and E2b, E4c) at
# the line between two face cells; e (E3d, E4b) a start on y = 0 moving out; f material B; g a start on z = 0 moving
# in, y = 0 met twice; E2c z = 0 first; E3 a fourth plane (b: an exit after
# it, c: a wrap before it); E4 a wrap after three planes (d: then the outlet z = LZ; e: the wrap before the third);
# K3 kept after three planes
LEGS3 = (
    ("E1a", "tri-wall", "Stokes", "A", 1e-4, [0.0937, 0.0113, 0.0057], [70.4, -101.6, -44.6], "exit"),
    ("E1b", "tri-wall", "NoDrag", "A", 1e-4, [0.0937, 0.0113, 0.0057], [70.4, -101.6, -44.6], "exit"),
    ("E1d", "tri-wall", "Stokes", "A", 1e-4, [0.09375, 0.0125, 0.0057], [70.3125, -109.375, -44.6], "exit"),
    ("E1e", "tri-wall", "Stokes", "A", 1e-4, [0.0937, 0.0, 0.0057], [70.4, -101.6, -44.6], "exit"),
    ("E1f", "tri-wall", "Stokes", "B", 1.5e-4, [0.0937, 0.0113, 0.0057], [70.4, -101.6, -44.6], "exit"),
    ("E1g", "tri-wall", "Stokes", "A", 1e-4, [0.0937, 0.0053, 0.0], [62.4, -151.6, 18.4], "exit"),
    ("E2a", "tri-out", "Stokes", "A", 1e-4, [0.0937, 0.0113, 0.0057], [70.4, -101.6, -44.6], "exit"),
    ("E2b", "tri-out", "Stokes", "A", 1e-4, [0.09375, 0.0125, 0.0057], [70.3125, -109.375, -44.6], "exit"),
    ("E2c", "tri-out", "Stokes", "A", 1e-4, [0.0937, 0.0113, 0.0021], [70.4, -101.6, -44.6], "exit"),
    ("E3a", "tri-wall", "Stokes", "A", 1e-4, [0.0213, 0.0113, 0.0057], [70.4, -151.6, -44.6], "lost"),
    ("E3b", "tri-wall", "Stokes", "A", 1e-4, [0.0937, 0.0113, 0.0057], [64.4, -171.6, -34.6], "lost"),
    ("E3c", "tri-per", "Stokes", "A", 1e-4, [0.1213, 0.0113, 0.0057], [70.4, -151.6, -44.6], "lost"),
    ("E3d", "tri-wall", "Stokes", "A", 1e-4, [0.0213, 0.0, 0.0057], [70.4, -101.6, -44.6], "lost"),
    ("E4a", "tri-per", "Stokes", "A", 1e-4, [0.0937, 0.0113, 0.0057], [70.4, -101.6, -44.6], "in"),
    ("E4b", "tri-per", "Stokes", "A", 1e-4, [0.0937, 0.0, 0.0057], [70.4, -91.6, -44.6], "in"),
    ("E4c", "tri-per", "Stokes", "A", 1e-4, [0.09375, 0.0125, 0.0057], [70.3125, -109.375, -44.6], "in"),
    ("E4d", "tri-per", "Stokes", "A", 1e-4, [0.0937, 0.0113, 0.0057], [80.4, -101.6, -66.6], "exit"),
    ("E4e", "tri-per", "Stokes", "A", 1e-4, [0.1437, 0.0113, 0.0057], [70.4, -101.6, -44.6], "in"),
    ("K3", "tri-wall", "Stokes", "A", 1e-4, [0.0213, 0.0113, 0.0057], [70.4, -101.6, -44.6], "in"),
)
WARN = "parcel(s) whose end position no cell holds"


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def mirror(v, n):
    r = 2.0 * dot(v, n)
    return [v[k] - r * n[k] for k in range(3)]


def march3(codes, x0, x1, v0, v1):
    """The rule on a box deck, the chord x0 -> x1 folded by each plane it meets: ('in', end, v) | ('exit', code,
    face, point, the velocity there, alpha, Af, planes) | ('lost', the image after the fourth plane, planes) |
    ('bound',). At a 201 face the rest of the chord moves by the period."""
    a, e, sa, ns, last = list(x0), list(x1), 0.0, [], None
    for _ in range(100):
        d = [e[k] - a[k] for k in range(3)]
        best = None
        for f, (n, c) in FACES.items():
            r = dot(n, d)
            if r > 0.0 and f != last:
                s = (c - dot(n, a)) / r
                if 0.0 <= s <= 1.0 and (best is None or s < best[0]):
                    best = (s, f, n, c)
        if best is None:
            v = list(v1)
            for n in ns:
                v = mirror(v, n)
            return ("in", e, v)
        s, f, n, c = best
        q = [a[k] + s * d[k] for k in range(3)]
        sq = sa + s * (1.0 - sa)
        code = codes[f] if f in codes else (300 if f in (3, 4, 5) else 400)
        if code == 300:
            ns.append(n)
            e = [e[k] - 2.0 * (dot(n, e) - c) * n[k] for k in range(3)]
            if len(ns) == 4:
                return ("lost", e, 4)
            a, sa, last = q, sq, f
        elif code == 201:
            sh = LX if f == 1 else -LX
            a, e, sa, last = [q[0] + sh, q[1], q[2]], [e[0] + sh, e[1], e[2]], sq, 3 - f
        else:
            v = [v0[k] + sq * (v1[k] - v0[k]) for k in range(3)]
            for m in ns:
                v = mirror(v, m)
            al = math.degrees(math.acos(min(1.0, dot(n, d) / math.sqrt(dot(d, d)))))
            return ("exit", code, f, q, v, al, AREA[f], len(ns), sa)
    return ("bound",)


def face_cells(f, q):
    """The face cells (1, f, m, n) of the box that hold the face point q: two on the line between two cells."""
    ax = {1: (1, 2), 2: (1, 2), 3: (0, 2), 4: (0, 2), 5: (0, 1), 6: (0, 1)}[f]
    out = [[]]
    for a in ax:
        L, N = (LX, LY, LZ)[a], (NX, NY, NZ)[a]
        h = L / N
        k = min(int(q[a] / h), N - 1)
        ks = {k + 1}
        for j in (k, k + 1):
            if 0 < j < N and abs(q[a] - j * h) <= 1.0e-12:
                ks |= {j, j + 1}
        out = [o + [m] for o in out for m in sorted(ks)]
    return [tuple([1, f] + o) for o in out]


def tri_deck(name):
    """deck-<name>/: the plane deck with y = LY and z = 0 planes too, x = LX coded TRI[name][2]; a 201 pair: each record
    of x = 0 and x = LX followed by its partner cell line."""
    d = deck(name, True)
    p = os.path.join(d, "bc.txt")
    rows, out, n4 = open(p).read().split("\n"), [], 0
    for r in rows:
        w = r.split()
        if len(w) == 6 and w[0] == "1" and w[1] == "4" and w[5] == "400":
            r = r[:r.rindex("400")] + "300"
            n4 += 1
        elif len(w) == 6 and w[0] == "1" and w[1] in ("1", "2"):
            code = TRI[name][int(w[1])]
            r = r[:r.rindex(w[5])] + str(code)
            if code == 201:
                pi, pf = (NX, 2) if w[1] == "1" else (1, 1)
                out.append(r)
                r = "   %6d%6d%6s%6s%6d%6d%6d%6d%6d" % (1, pi, w[2], w[3], pf, 1, 0, 0, 1)
        out.append(r)
    assert n4 == NX * NZ, n4
    open(p, "w").write("\n".join(out))
    return d


def warn_count(out):
    """the step-1 count of the 'no cell holds' warning (0 without one); -1 for any other such line"""
    ws = [ln for ln in out.splitlines() if WARN in ln]
    if not ws:
        return 0
    w = ws[0].split()
    return int(w[3]) if len(ws) == 1 and w[:3] == ["[WARNING]", "step", "1:"] and w[3].isdigit() else -1


def run3(drv, leg):
    name, dk, law, mat, dp, x0, v0, want = leg
    d = os.path.join(HERE, "OUTPUT", "tri-" + name)
    os.makedirs(os.path.join(d, "OUTPUT"))
    ini = open(os.path.join(HERE, "input.ini")).read()
    open(os.path.join(d, "input.ini"), "w").write(ini.replace("drag          = NoDrag", "drag          = " + law))
    with open(os.path.join(d, "pop.txt"), "w") as f:
        f.write("material group x y z u v w T d N\n%s 1 %s %s %r %r %r\n" % (
            mat, " ".join(repr(q) for q in x0), " ".join(repr(q) for q in v0), T3, dp, N3))
    os.symlink(os.path.join("..", "deck-" + dk), os.path.join(d, "INPUT"))
    here = os.getcwd()
    os.chdir(d)
    rc, out, err, log = st.run(drv, ["impact", 1, DT3, 1, "OUTPUT/end.bin"], "impact", fails=fails)
    os.chdir(here)
    return d, rc, out, log


def judge3(drv, models, oka, ng, rhow):
    """M5 to M8 on every leg of LEGS3, one run each."""
    for leg in LEGS3:
        name, dk, law, mat, dp, x0, v0, want = leg
        p = {"mat": mat, "d": dp, "N": N3}
        T = tau(p)
        x1 = [x0[k] + DT3 * v0[k] for k in range(3)]
        ug = [UG, 0.0, 0.0]
        v1 = list(v0) if law == "NoDrag" else [v0[k] + DT3 * (ug[k] - v0[k]) / T for k in range(3)]
        res = march3(TRI[dk], x0, x1, v0, v1)
        if res[0] != want or (res[0] == "exit" and res[7] != 3):
            fails.append("M5 %s: the closed form gives %r, the leg was designed for %s after three planes" % (
                name, res[:3], want))
            continue
        d, rc, out, log = run3(drv, leg)
        if rc != 0:
            continue
        lost = warn_count(out)
        try:
            ex = [r for r in ipf_rows(os.path.join(d, "OUTPUT", "outloc-%s.bin" % mat))]
        except (OSError, ValueError, IndexError, KeyError) as exc:
            fails.append("M5 %s: OUTPUT/outloc-%s.bin unreadable: %s" % (name, mat, exc))
            continue
        imp = [ln.split() for ln in log if ln.startswith("IMPACT")]
        par = [ln.split() for ln in log if ln.startswith("PARCEL")]
        if res[0] == "lost":
            dx = max(abs(ex[0][k] - q) for k, q in zip(("X", "Y", "Z"), res[1])) if len(ex) == 1 else float("inf")
            print("  M8 %s (%s): lost at a fourth plane, warning count %d, %d exit record(s) %r, the image %.1e m off" %
                  (name, dk, lost, len(ex), [r.get("bc") for r in ex], dx))
            if lost != 1:
                fails.append("M8 %s: the loss count %d, expected 1" % (name, lost))
            if len(ex) != 1 or ex[0].get("bc") != 0 or imp or par:
                fails.append("M8 %s: %d exit record(s) %r, %d IMPACT and %d PARCEL line(s), expected one record bc 0" %
                             (name, len(ex), [r.get("bc") for r in ex], len(imp), len(par)))
            elif not dx <= 1.0e-12:
                fails.append("M8 %s: the record at %r, the image after the fourth plane %r (%.3e m)" % (
                    name, [ex[0][k] for k in ("X", "Y", "Z")], res[1], dx))
            continue
        if lost != 0:
            fails.append("M5 %s: the loss count %d, expected 0" % (name, lost))
        if res[0] == "in":
            vm = math.sqrt(dot(res[2], res[2]))
            if len(par) != 1 or ex:
                fails.append("M7 %s: %d PARCEL line(s), %d exit record(s), expected the parcel kept" % (
                    name, len(par), len(ex)))
                continue
            xs, vs = [float(q) for q in par[0][6:9]], [float(q) for q in par[0][9:12]]
            dx = max(abs(a - b) for a, b in zip(xs, res[1]))
            dv = max(abs(a - b) for a, b in zip(vs, res[2])) / vm
            print("  M7 %s (%s): kept at (%.6f, %.6f, %.6f), %.1e m and %.1e of |v| off the closed form" % (
                name, dk, *xs, dx, dv))
            if not (dx <= 1.0e-12 and dv <= 1.0e-12):
                fails.append("M7 %s: the end (%r, %r), the closed form (%r, %r)" % (name, xs, vs, res[1], res[2]))
            continue
        _, code, f, q, vq, al, af, npl, sa = res
        cand = face_cells(f, q)
        # each plane's restart 1e-12 m inside moves the chord's start off the folded line by at most that: the last
        # chord, from the last plane to the end image, turns by at most npl 1e-12 m over its length, and its crossing
        # moves on the face by at most npl 1e-12 m / cos(alpha)
        atol = math.degrees(npl * 1.0e-12 / ((1.0 - sa) * math.sqrt(sum((x1[k] - x0[k]) ** 2 for k in range(3)))))
        ptol = npl * 1.0e-12 / math.cos(math.radians(al))
        vm = math.sqrt(dot(vq, vq))
        sp = math.sqrt(dot(v1, v1))
        if len(ex) != 1 or ex[0].get("bc") != code:
            fails.append("M5 %s: %d exit record(s) %r, expected one through %d" % (name, len(ex),
                                                                                [r.get("bc") for r in ex], code))
        if len(ex) == 1:
            r = ex[0]
            dx = max(abs(r[k] - c) for k, c in zip(("X", "Y", "Z"), q))
            da, dA, du = abs(r["alpha"] - al), abs(r["Af"] - af) / af, abs(r["|u_p|"] - sp) / sp
            print("  M5 %s (%s): the record bc %d, point %.1e m (bound %.1e), alpha %.9f (%.1e degree, bound %.1e), Af "
                  "%.1e, |u_p| %.1e off the closed form" % (name, dk, r["bc"], dx, ptol, r["alpha"], da, atol, dA, du))
            if not dx <= ptol:
                fails.append("M5 %s: the exit point %r, the closed form %r (%.3e m, bound %.3e)" % (
                    name, [r[k] for k in ("X", "Y", "Z")], q, dx, ptol))
            if not da <= atol:
                fails.append("M5 %s: alpha %r, the closed form %r degree (bound %.3e)" % (name, r["alpha"], al, atol))
            if not dA <= 1.0e-12:
                fails.append("M5 %s: Af %r, the closed form %r" % (name, r["Af"], af))
            if not du <= 1.0e-12:
                fails.append("M5 %s: |u_p| %r, the closed form %r" % (name, r["|u_p|"], sp))
        cell = tuple(int(c) for c in imp[0][6:10]) if len(imp) == 1 else None
        if len(imp) != 1 or int(imp[0][5]) != code or cell not in cand:
            fails.append("M5 %s: IMPACT line(s) %r, expected one through %d in %r" % (name, [w[5:10] for w in imp],
                                                                                    code, cand))
        if len(imp) == 1:
            dv = max(abs(float(imp[0][13 + k]) - vq[k]) for k in range(3)) / vm
            print("  M5 %s: IMPACT %s cell %r, its velocity %.1e of |v| off the closed form" % (name, imp[0][5], cell,
                                                                                               dv))
            if not dv <= 1.0e-12:
                fails.append("M5 %s: the impact velocity %r, the closed form %r" % (name, imp[0][13:16], vq))
        if code != 301:
            continue
        M = ta.parcel_mass(p, RHO)
        nrm = FACES[f][0]
        E = ta.erosion_ratio(models[MATS.index(mat)], vm, math.asin(min(1.0, abs(dot(vq, nrm)) / vm)), dp, oka, ng,
                             rhow)
        zs = {z["title"]: z for z in walltec.read(os.path.join(d, "OUTPUT", "wall.tec"))["zones"]}
        z = zs.get("B1F2")
        if z is None:
            fails.append("M6 %s wall.tec: zones %r, no B1F2" % (name, sorted(zs)))
            continue
        keys = [(1, 2, int(round(hi[1] / (LY / NY))), int(round(hi[2] / (LZ / NZ)))) for lo, hi in cells(z)]
        gm_ = dict(zip(keys, z["cells"]["g-" + mat]))
        book = cell if cell in cand else next((c for c in cand if gm_.get(c, 0.0) != 0.0), cand[0])
        hit, worst = [], 0.0
        for c, (lo, hi) in enumerate(cells(z)):
            area = (hi[1] - lo[1]) * (hi[2] - lo[2])
            gm, ge = z["cells"]["g-" + mat][c], z["cells"]["g-ero"][c]
            mine = keys[c] == book
            for nm_, got, w_ in (("g-" + mat, gm, M / (area * DT3) if mine else 0.0),
                                 ("g-ero", ge, M * E / (area * DT3) if mine else 0.0)):
                if w_ != 0.0:
                    worst = max(worst, abs(got - w_) / w_)
                if (w_ == 0.0 and got != 0.0) or abs(got - w_) > 1.0e-12 * abs(w_):
                    fails.append("M6 %s wall.tec cell %r %s: %r, expected %r" % (name, keys[c], nm_, got, w_))
            if gm != 0.0:
                hit.append(keys[c])
        print("  M6 %s: wall.tec cell(s) hit %r, g-%s and g-ero %.1e off M and M E (E %.12e)" % (name, hit, mat,
                                                                                               worst, E))



# Starts on a plane moving out (M9), one stage, dt 1e-3: R on the plane deck rotated by ROT, S on the plane deck, the
# start past y = 0 by g (the rule from its foot on the plane); E1c and C2 chords beside the edge y = z = 0 on the side
# where the walk meets the second plane at its start; C60 the chord through the edge of two planes at 60 degrees
# (deck c60, the corner deck sheared), the second and third planes met 1e-12 cos(60) m past them after a restart
ROT = (0.37, 0.61, -0.23)
BAND9 = 1.0e-12 * math.sqrt((LX / NX) ** 2 + (LY / NY) ** 2 + (LZ / NZ) ** 2)
BIG = 100.0


def tol9(dk):
    """the clamp's tolerance on deck dk, at most: every cell's span under 1 m and every node within 0.2 m of the
    origin, deck big (the plane deck scaled by BIG) its cells' band, 1e-12 of a 6.1 m span"""
    sc = BIG if dk == "big" else 1.0
    return max(BAND9 * sc, 1.0e-12 + 64.0 * 2.0 ** -52 * 0.2 * sc)


CODES9 = {"plane": {1: 400, 2: 301, 3: 300, 4: 400, 5: 400, 6: 400}, "corner": {1: 400, 2: 301, 3: 300, 4: 400, 5: 300,
                                                                                6: 400}}
CODES9["rot"] = CODES9["big"] = CODES9["plane"]
PHI = math.radians(60.0)
# (leg, deck, drag, material, d, x0, v0, g): x0 and v0 before the rotation or the scaling, the start at y0 - g [m];
# S3 on deck big half its cells' band past y = 0, past the set-back
LEGS9 = (
    ("R1", "rot", "NoDrag", "A", 1e-4, [0.131, 0.0, 0.0213], [40.0, -20.0, 3.0], 3.0e-14),
    ("R2", "rot", "NoDrag", "A", 1e-4, [0.1213, 0.0, 0.0337], [55.0, -31.0, -7.0], 3.0e-14),
    ("R3", "rot", "NoDrag", "A", 1e-4, [0.0631, 0.0, 0.0213], [30.0, -79.0, 10.0], 3.0e-14),
    ("R4", "rot", "Stokes", "A", 1e-4, [0.131, 0.0, 0.0213], [40.0, -20.0, 3.0], 3.0e-14),
    ("S1", "plane", "NoDrag", "A", 1e-4, [0.131, 0.0, 0.0213], [40.0, -20.0, 3.0], 1.0e-16),
    ("S2", "plane", "Stokes", "A", 1e-4, [0.1213, 0.0, 0.0337], [55.0, -31.0, -7.0], 0.98 * BAND9),
    ("S3", "big", "NoDrag", "A", 1e-4, [0.131, 0.0, 0.0213], [40.0, -20.0, 3.0], 0.5 * BIG * BAND9),
    ("E1c", "tri-wall", "Stokes", "A", 1e-4, [0.0937, 0.0113, 0.00565 + 3.0e-14], [70.4, -101.6, -50.8], 0.0),
    ("C2", "corner", "Stokes", "A", 1e-4, [0.13, 0.0113, 0.00565 - 3.0e-14], [70.4, -101.6, -50.8], 0.0),
    ("C60", "c60", "NoDrag", "A", 1e-4, None, None, 0.0),
)
# C60: aimed at the edge point (XE60, 0, 0) at TE60 from the angle TH60 inside the corner, radius RHO60
XE60, TE60, TH60, RHO60, VX60 = 0.132, 3.0e-4, math.radians(23.0), 0.01, 40.0


def c60_leg():
    """x0, v0 of C60 and its closed form: the chord unfolded reaches x = LX in the copy of the corner past its edge
    (angles 180 to 240 degrees), which three mirrors (an odd count) take back by the reflection about the line at 120
    degrees; NoDrag: ('exit', 301, 2, point, velocity, alpha, Af, 3, the fraction at the edge)."""
    y0, z0 = RHO60 * math.cos(TH60), RHO60 * math.sin(TH60)
    x0 = [XE60 - VX60 * TE60, y0, z0]
    v0 = [VX60, -y0 / TE60, -z0 / TE60]
    tw = (LX - x0[0]) / VX60
    assert TE60 < tw <= DT3
    u = [x0[k] + tw * v0[k] for k in range(3)]
    th = math.degrees(math.atan2(u[2], u[1])) % 360.0
    assert 185.0 < th < 235.0, th
    m = (math.cos(2.0 * PHI), math.sin(2.0 * PHI))
    def ref(w):
        r = 2.0 * (w[1] * m[0] + w[2] * m[1])
        return [w[0], r * m[0] - w[1], r * m[1] - w[2]]
    q, vq = ref(u), ref(v0)
    al = math.degrees(math.acos(VX60 / math.sqrt(dot(v0, v0))))
    return x0, v0, ("exit", 301, 2, q, vq, al, AREA[2], 3, TE60 / DT3)


def unshear(q):
    """a point of deck c60 in the corner deck's coordinates (the shear y = y0 + z cot(60) undone)"""
    return [q[0], q[1] - q[2] / math.tan(PHI), q[2]]


def rotm(a, b, c):
    ca, sa, cb, sb, cc, sc = math.cos(a), math.sin(a), math.cos(b), math.sin(b), math.cos(c), math.sin(c)
    rz, ry, rx = [[ca, -sa, 0.0], [sa, ca, 0.0], [0.0, 0.0, 1.0]], [[cb, 0.0, sb], [0.0, 1.0, 0.0], [-sb, 0.0, cb]], \
        [[1.0, 0.0, 0.0], [0.0, cc, -sc], [0.0, sc, cc]]
    mm = lambda p, q: [[sum(p[i][k] * q[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    return mm(mm(rz, ry), rx)


RM = rotm(*ROT)


def rot(v):
    return [sum(RM[i][k] * v[k] for k in range(3)) for i in range(3)]


def big_deck():
    """deck-big/: the plane deck, its nodes scaled by BIG (cells of 6.1 m span, their band 6.1e-12 m)."""
    src, d = os.path.join(HERE, "OUTPUT", "deck-plane"), os.path.join(HERE, "OUTPUT", "deck-big")
    shutil.copytree(src, d, symlinks=True)
    p = os.path.join(d, "solfile.tec")
    L = open(p).read().split("\n")
    head, vals = L[:4], [float(x) for x in L[4:] if x.strip()]
    nn = (NX + 1) * (NY + 1) * (NZ + 1)
    vals[:3 * nn] = [BIG * v for v in vals[:3 * nn]]
    open(p, "w").write("\n".join(head + ["  %.17e" % v for v in vals]) + "\n")


def rot_deck():
    """deck-rot/: the plane deck, its nodes and gas velocity rotated by RM."""
    src, d = os.path.join(HERE, "OUTPUT", "deck-plane"), os.path.join(HERE, "OUTPUT", "deck-rot")
    shutil.copytree(src, d, symlinks=True)
    p = os.path.join(d, "solfile.tec")
    L = open(p).read().split("\n")
    head, vals = L[:4], [float(x) for x in L[4:] if x.strip()]
    nn, nc = (NX + 1) * (NY + 1) * (NZ + 1), NX * NY * NZ
    assert len(vals) == 3 * nn + 18 * nc, len(vals)
    P = [rot([vals[i], vals[nn + i], vals[2 * nn + i]]) for i in range(nn)]
    cv = vals[3 * nn:]
    G = [rot([cv[nc + i], cv[2 * nc + i], cv[3 * nc + i]]) for i in range(nc)]
    rest = cv[:nc] + [g[0] for g in G] + [g[1] for g in G] + [g[2] for g in G] + cv[4 * nc:]
    open(p, "w").write("\n".join(head + ["  %.17e" % q[k] for k in range(3) for q in P] + ["  %.17e" % v for v in rest])
                       + "\n")


def c60_deck():
    """deck-c60/: the corner deck, its nodes sheared y -> y + z cot(60): the planes z = 0 and y = z cot(60) meet at 60
    degrees along the x axis; the faces stay plane and the face cells' areas as they were."""
    src, d = os.path.join(HERE, "OUTPUT", "deck-corner"), os.path.join(HERE, "OUTPUT", "deck-c60")
    shutil.copytree(src, d, symlinks=True)
    p = os.path.join(d, "solfile.tec")
    L = open(p).read().split("\n")
    head, vals = L[:4], [float(x) for x in L[4:] if x.strip()]
    nn = (NX + 1) * (NY + 1) * (NZ + 1)
    vals[nn:2 * nn] = [vals[nn + i] + vals[2 * nn + i] / math.tan(PHI) for i in range(nn)]
    open(p, "w").write("\n".join(head + ["  %.17e" % v for v in vals]) + "\n")


def judge9(drv):
    """M9 on every leg of LEGS9, one run each."""
    for name, dk, law, mat, dp, x0, v0, g in LEGS9:
        p = {"mat": mat, "d": dp, "N": N3}
        if dk == "c60":
            x0, v0, res = c60_leg()
        x1 = [x0[k] + DT3 * v0[k] for k in range(3)]
        v1 = list(v0) if law == "NoDrag" else [v0[k] + DT3 * ([UG, 0.0, 0.0][k] - v0[k]) / tau(p) for k in range(3)]
        if dk != "c60":
            res = march3(CODES9.get(dk, TRI.get(dk)), x0, x1, v0, v1)
        if res[0] != "exit":
            fails.append("M9 %s: the closed form gives %r, the leg was designed for an exit" % (name, res[:3]))
            continue
        _, code, f, q, vq, al, af, npl, sa = res
        sc = BIG if dk == "big" else 1.0
        R = rot if dk == "rot" else (lambda v: [sc * c for c in v])
        xs = R([x0[0], x0[1] - g / sc, x0[2]])
        d = os.path.join(HERE, "OUTPUT", "m9-" + name)
        os.makedirs(os.path.join(d, "OUTPUT"))
        ini = open(os.path.join(HERE, "input.ini")).read()
        open(os.path.join(d, "input.ini"), "w").write(ini.replace("drag          = NoDrag", "drag          = " + law))
        with open(os.path.join(d, "pop.txt"), "w") as fp:
            fp.write("material group x y z u v w T d N\n%s 1 %s %s %r %r %r\n" % (
                mat, " ".join(repr(c) for c in xs), " ".join(repr(c) for c in R(v0)), T3, dp, N3))
        os.symlink(os.path.join("..", "deck-" + dk), os.path.join(d, "INPUT"))
        here = os.getcwd()
        os.chdir(d)
        rc, out, err, log = st.run(drv, ["impact", 1, DT3, 1, "OUTPUT/end.bin"], "impact", fails=fails)
        os.chdir(here)
        if rc != 0:
            continue
        lost = warn_count(out)
        try:
            ex = ipf_rows(os.path.join(d, "OUTPUT", "outloc-%s.bin" % mat))
        except (OSError, ValueError, IndexError, KeyError) as exc:
            fails.append("M9 %s: OUTPUT/outloc-%s.bin unreadable: %s" % (name, mat, exc))
            continue
        imp = [ln.split() for ln in log if ln.startswith("IMPACT")]
        Q, VQ = R(q), R(vq)
        # a start past a plane by at most tol9, set back 1e-12 m: the folded chord's start off by npl (1e-12 + tol9)
        # at most; the end image exact, or (R, S) off by the start's own g past the plane, within that
        e9 = npl * (1.0e-12 + tol9(dk))
        atol = math.degrees(e9 / ((1.0 - sa) * sc * math.sqrt(sum((x1[k] - x0[k]) ** 2 for k in range(3)))))
        ptol = e9 / math.cos(math.radians(al))
        vm, sp, af = sc * math.sqrt(dot(vq, vq)), sc * math.sqrt(dot(v1, v1)), sc * sc * af
        if lost != 0:
            fails.append("M9 %s: the loss count %d, expected 0" % (name, lost))
        if len(ex) != 1 or ex[0].get("bc") != code:
            fails.append("M9 %s: %d exit record(s) %r, expected one through %d" % (name, len(ex),
                                                                                [r.get("bc") for r in ex], code))
        if len(ex) == 1:
            r = ex[0]
            dx = max(abs(r[k] - c) for k, c in zip(("X", "Y", "Z"), Q))
            da, dA, du = abs(r["alpha"] - al), abs(r["Af"] - af) / af, abs(r["|u_p|"] - sp) / sp
            print("  M9 %s (%s, %d plane(s), start %.1e m off): the record bc %d, point %.1e m (bound %.1e), alpha "
                  "%.9f (%.1e degree, bound %.1e), Af %.1e, |u_p| %.1e off the closed form" % (
                      name, dk, npl, g, r["bc"], dx, ptol, r["alpha"], da, atol, dA, du))
            if not dx <= ptol:
                fails.append("M9 %s: the exit point %r, the closed form %r (%.3e m, bound %.3e)" % (
                    name, [r[k] for k in ("X", "Y", "Z")], Q, dx, ptol))
            if not da <= atol:
                fails.append("M9 %s: alpha %r, the closed form %r degree (bound %.3e)" % (name, r["alpha"], al, atol))
            if not dA <= 1.0e-12:
                fails.append("M9 %s: Af %r, the closed form %r" % (name, r["Af"], af))
            if not du <= 1.0e-12:
                fails.append("M9 %s: |u_p| %r, the closed form %r" % (name, r["|u_p|"], sp))
        cand = face_cells(f, unshear(q) if dk == "c60" else q)
        cell = tuple(int(c) for c in imp[0][6:10]) if len(imp) == 1 else None
        if len(imp) != 1 or int(imp[0][5]) != code or cell not in cand:
            fails.append("M9 %s: IMPACT line(s) %r, expected one through %d in %r" % (name, [w[5:10] for w in imp],
                                                                                    code, cand))
        if len(imp) == 1:
            dv = max(abs(float(imp[0][13 + k]) - VQ[k]) for k in range(3)) / vm
            print("  M9 %s: IMPACT %s cell %r, its velocity %.1e of |v| off the closed form" % (name, imp[0][5], cell,
                                                                                               dv))
            if not dv <= 1.0e-12:
                fails.append("M9 %s: the impact velocity %r, the closed form %r" % (name, imp[0][13:16], VQ))


def ipf_rows(path):
    head, r = ipf.read(path)
    return [{n: r[n][k].item() for n in r.dtype.names} for k in range(len(r))]


def main():
    drv = os.path.abspath(sys.argv[1])
    shutil.rmtree(os.path.join(HERE, "OUTPUT"), ignore_errors=True)
    os.makedirs(os.path.join(HERE, "OUTPUT"))
    deck("plane", False)
    deck("corner", True)
    models, oka, ng, rhow = ta.erosion_constants(os.path.join(HERE, "input.ini"))
    for tag in ("nodrag-plane", "nodrag-corner"):
        d, imp = run(drv, tag)
        judge_nodrag(tag, d, imp, models, oka, ng, rhow)
    d, imp = run(drv, "stokes")
    judge_stokes(imp)
    for name in TRI:
        tri_deck(name)
    judge3(drv, models, oka, ng, rhow)
    rot_deck()
    c60_deck()
    big_deck()
    judge9(drv)
    if fails:
        for f in fails:
            print("[FAIL] " + f)
        print("[FAIL] %d failures" % len(fails))
        sys.exit(1)
    print("[PASS] step-wall-mirror: the impact after a mirror in the step is the folded trajectory's crossing")


main()

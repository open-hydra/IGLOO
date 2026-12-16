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
    if fails:
        for f in fails[:40]:
            print("[FAIL] " + f)
        print("[FAIL] %d failures" % len(fails))
        sys.exit(1)
    print("[PASS] step-wall-mirror: the impact after a mirror in the step is the folded trajectory's crossing")


main()

#!/usr/bin/env python3
"""step-chord-walk: the end of a time-accurate step whose chord crosses a face between two cells (or a connection, a
periodic face, a symmetry plane) before the face it leaves the domain through, and the stage lookup past faces
between cells, inside the domain or before a plane. stepdrive impact (the IMPACT lines: exit code and cell, position,
impact velocity; the BOOK lines; the SRC lines, the last stage's deposit per cell).

Decks (tools/make_box_case.py, built in OUTPUT/): x[0,0.15] y[0,0.05] z[0,0.05], 3 x 2 x 2 cells, gas at rest along y
and z; "plane": y = 0 a symmetry plane (300), x = 0.15 a wall (301); "outlet": the same with x = 0.15 an outlet
(400); "corner200": "plane" with z = 0 a 200 face (reflects: not a wedge); "periodic": y = 0 / 0.05 a periodic pair
(201), z = 0 a plane, x = 0.15 a wall; "conn": two blocks of one cell along x joined by a connection (101), y = 0 a
plane in both, x = 0.15 a wall; "stage": "plane" with 4 cells along x and the gas velocity 2 m/s in the row y < 0.025,
12 m/s above; "xrow": 15 x 2 x 2 cells, the gas velocity UX0 + UX1 (i - 1) + UX2 (i - 1)^2 in the cells of column i
(1 to 85 m/s: not linear, so that at gas order 2 a dual cell other than the stage's gives another gas), "xrow3" the
same with 3 cells along y. Every other face is an outlet (400). Twins: each deck in one cell (no face
between two cells; the conn legs run on "plane"'s). [IGLOO-Erosion]: ../step-wall's.
  M1  NoDrag, 1 stage, dt 1e-3, gas orders 1 and 2: per leg the outcome of the straight line continued through faces
      between cells and connections, folded by planes, wrapped by the periodic pair: the exit code, the exit position
      (1e-10 m) and the impact velocity (1e-12 of |v|), or the end position (1e-10 m) and velocity (1e-12); every parcel
      in flight or ended with a non-zero code (the census), no exit record with bc 0, no 'no cell holds' warning
  M2  NoDrag: wall.tec per wall cell g-A and g-ero against M and M E (Oka) at M1's impacts over the step (1e-12)
  M3  NoDrag: two steps of dt/2 against one of dt: the same exits and end states (1e-10 m, 1e-12 of |v|)
  M4  every leg (NoDrag; Stokes, one step and two half steps; gas order 1) against its twin on the one-cell deck: the
      same exit code, position (1e-10 m) and velocity (1e-10 of |v|)
  M5  Stokes, 3 stages, dt 2.5e-3 (dt/tau 0.31), deck "plane": every impact velocity against the exact relaxation at the
      exact crossing within twice the leading term of the chord's interpolation error, |v0 - u_g| h^2 th (1 - th)/2
      |u_gx/v0x| (h = dt/tau, th = t_c/dt)
  M6  Stokes, 3 stages, dt 1e-3, deck "stage", gas order 1: a parcel whose second stage state lies past the plane beyond
      the face y = 0.025: its end state (1e-12) and the gas's books of P_x and P_y (1e-9 of the parcel's start momentum)
      against the stage rows with each stage looked up at its mirror image (the gas of the image's row)
  M7  Stokes: the parcels in flight after one step of dt and after two of dt/2: end velocities within twice the
      leading term of their difference, |v0 - u_g| 7 h^4/192 (the 3-stage rows' local error h^4/24 less two half
      steps' h^4/192)
  M8  Stokes, dt 1e-3, decks "xrow" and "xrow3", gas orders 1 and 2, 2 and 3 stages: one parcel moving along x whose
      stage states lie 1 to 4 faces from the step-start cell, forwards and backwards: the end state (1e-12 m, 1e-12 of
      |v|), the books of P_x (1e-9 of the start momentum) and the last stage's deposit per cell (1e-9 of the largest)
      against the stage rows with each stage's gas that of the cell holding it (order 1) or interpolated between the
      two column centres around it (order 2), its force in that cell (order 1) or shared 1/8 to each of the eight
      cells around its dual cell (order 2). With 2 stages the deposit printed is that of the far stage. The two decks
      give the walk's step count Nx + Ny + Nz + 2 both parities (21, 22)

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

LX, LY, LZ = 0.15, 0.05, 0.05
UG, MU, RHO = 2.0, 1.8e-5, {"A": 2950.0, "B": 1000.0}
assert UG != 0.0, "the Stokes impact bound is proportional to |u_gx/v0x|: it needs a gas moving along x (UG != 0)"
DT, DTS, DTG = 1.0e-3, 2.5e-3, 1.0e-3
D0, DS = 2.0e-5, 3.0e-5
U_ROWS = (2.0, 12.0)
COMMON = ["--no-inlet", "--ny", "2", "--nz", "2", "--ug", repr(UG)]
#: deck: (make_box_case options, bc edit, what each face does: xhi, ylo, yhi, zlo, zhi; 'fold', 'wrap' or an exit code)
DECKS = {"plane": (["--outlet-code", "301", "--sym-face", "3", "--nx", "3"], None, (301, "fold", 400, 400, 400)),
         "outlet": (["--sym-face", "3", "--nx", "3"], None, (400, "fold", 400, 400, 400)),
         "corner200": (["--outlet-code", "301", "--sym-face", "5", "--nx", "3"], "y200",
                       (301, "fold", 400, "fold", 400)),
         "periodic": (["--outlet-code", "301", "--periodic-y", "--sym-face", "5", "--nx", "3"], None,
                      (301, "wrap", "wrap", "fold", 400)),
         "conn": (["--outlet-code", "301", "--blocks", "2", "--nx", "2"], "y300", (301, "fold", 400, 400, 400)),
         "stage": (["--outlet-code", "301", "--sym-face", "3", "--nx", "4"], "urow", (301, "fold", 400, 400, 400)),
         "xrow": (["--nx", "15"], "ux", None),
         "xrow3": (["--nx", "15", "--ny", "3"], "ux", None)}
#: a deck moved along y (its legs in the deck's own frame): "corner200" lies 1 m off the axis x, so that its face y = 0
#  is a 200 face that reflects (its normal radial about the axis), not a wedge face
YOFF = {"corner200": 1.0}
TWIN = {"plane": "plane", "outlet": "outlet", "corner200": "corner200", "periodic": "periodic", "conn": "plane"}
#: NoDrag legs: deck -> [(label, sequence, x0, v0)]
LEGS = {"plane": [("W0", "wall", (0.13, 0.0141, 0.0141), (40.0, 0.0, 0.0)),
                  ("W1", "y face, wall", (0.13, 0.022, 0.0141), (40.0, 10.0, 0.0)),
                  ("W2", "x face, y face, wall", (0.09, 0.022, 0.0141), (80.0, 10.0, 0.0)),
                  ("P0", "plane", (0.0766, 0.0201, 0.0141), (10.0, -30.0, 0.0)),
                  ("P1", "y face, plane", (0.0766, 0.0255, 0.0141), (10.0, -30.0, 0.0)),
                  ("P2", "plane, y face", (0.0766, 0.003, 0.0141), (10.0, -40.0, 0.0)),
                  ("P3", "y face, plane, wall", (0.128, 0.0255, 0.0141), (25.0, -35.0, 0.0)),
                  ("P4", "plane, y face, wall", (0.125, 0.002, 0.0141), (30.0, -60.0, 0.0))],
        "outlet": [("U0", "outlet", (0.13, 0.0141, 0.0141), (40.0, 0.0, 0.0)),
                   ("U1", "y face, outlet", (0.13, 0.022, 0.0141), (40.0, 10.0, 0.0)),
                   ("U2", "plane, outlet", (0.13, 0.004, 0.0141), (40.0, -20.0, 0.0))],
        "corner200": [("N0", "200", (0.0766, 0.0141, 0.0141), (10.0, -20.0, 0.0)),
                      ("N1", "y face, 200", (0.0766, 0.0255, 0.0141), (10.0, -30.0, 0.0)),
                      ("N2", "plane, 200, wall", (0.13, 0.0141, 0.004), (40.0, -30.0, -20.0)),
                      ("N3", "plane, 200", (0.0766, 0.006, 0.004), (10.0, -15.0, -20.0))],
        "periodic": [("R0", "periodic", (0.0766, 0.03, 0.0141), (10.0, 40.0, 0.0)),
                     ("R1", "y face, periodic", (0.0766, 0.022, 0.0141), (10.0, 40.0, 0.0)),
                     ("R2", "periodic, wall", (0.13, 0.045, 0.0141), (40.0, 20.0, 0.0)),
                     ("R3", "y face, periodic, wall", (0.13, 0.022, 0.0141), (40.0, 60.0, 0.0)),
                     ("R4", "plane, periodic, wall", (0.13, 0.045, 0.004), (40.0, 20.0, -20.0)),
                     ("R5", "plane, periodic", (0.0766, 0.045, 0.004), (10.0, 20.0, -20.0))],
        "conn": [("C0", "101", (0.07, 0.0141, 0.0141), (20.0, 0.0, 0.0)),
                 ("C1", "y face, 101", (0.065, 0.022, 0.0141), (20.0, 10.0, 0.0)),
                 ("C2", "101, wall", (0.07, 0.0141, 0.0141), (90.0, 0.0, 0.0)),
                 ("C3", "101, y face, wall", (0.07, 0.022, 0.0141), (90.0, 10.0, 0.0)),
                 ("C4", "y face, 101, wall", (0.06, 0.024, 0.0141), (100.0, 10.0, 0.0)),
                 ("C5", "plane, 101, y face, outlet y = 0.05", (0.073, 0.001, 0.0141), (60.0, -60.0, 0.0)),
                 ("C6", "plane, 101", (0.073, 0.001, 0.0141), (30.0, -20.0, 0.0))]}
#: Stokes legs on "plane" (d 3e-5)
SLEGS = [("S0", "wall", (0.1361, 0.0141, 0.0141), (12.0, 3.0, 0.0)),
         ("S1", "y face, wall", (0.1361, 0.0225, 0.0141), (12.0, 3.0, 0.0)),
         ("S2", "x face, y face, wall", (0.0981, 0.0225, 0.0141), (30.0, 3.0, 0.0)),
         ("S3", "y face, plane, wall", (0.1361, 0.0262, 0.0141), (12.0, -40.0, 0.0)),
         ("S4", "y face, plane", (0.0766, 0.0262, 0.0141), (3.0, -16.0, 0.0)),
         ("S5", "no face", (0.0766, 0.0141, 0.0141), (3.0, 2.0, 0.0))]
#: the stage leg on "stage" (d 3e-5)
GLEG = ("G1", "stage past y face and plane", (0.06, 0.0262, 0.0141), (5.0, -40.0, 0.0))
#: the stage legs on "xrow", "xrow3" (d 3e-5): one parcel each, along x; the gas of column i
KLEGS = [("K1", (0.0266, 0.0141, 0.0141), 12.0), ("K2", (0.0266, 0.0141, 0.0141), 22.0),
         ("K3", (0.0266, 0.0141, 0.0141), 32.0), ("K4", (0.0266, 0.0141, 0.0141), 42.0),
         ("K5", (0.1234, 0.0141, 0.0141), -30.0)]
NXR, UX0, UX1, UX2 = 15, 1.0, 2.5, 0.25
fails = []


def ucol(i0):
    """the gas velocity of column i0 + 1 of the decks xrow and xrow3"""
    return UX0 + UX1 * i0 + UX2 * i0 * i0


def deck(name, one=False):
    opts, edit, _ = DECKS[name]
    tag = name + ("-1" if one else "")
    d = os.path.join(HERE, "OUTPUT", "deck-" + tag)
    args = COMMON + opts
    if one:
        args = [("1" if p in ("--nx", "--ny", "--nz") else a) for p, a in zip([""] + args, args)]
    subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), d] + args,
                   check=True, stdout=subprocess.DEVNULL)
    nrec = {"y200": (1, 3), "y300": (None, 3)}.get(edit)
    if nrec:
        rows = open(os.path.join(d, "bc.txt")).read().split("\n")
        n = 0
        for i, r in enumerate(rows):
            w = r.split()
            if len(w) == 6 and (nrec[0] is None or w[0] == str(nrec[0])) and w[1] == str(nrec[1]) and w[5] == "400":
                rows[i] = r[:r.rindex("400")] + ("200" if edit == "y200" else "300")
                n += 1
        assert n > 0, (name, edit)
        open(os.path.join(d, "bc.txt"), "w").write("\n".join(rows))
    if name in YOFF:
        p = os.path.join(d, "solfile.tec")
        L = open(p).read().split("\n")
        z0 = next(i for i, ln in enumerate(L) if ln.lstrip().startswith("Zone"))
        dims = dict(w.split("=") for w in L[z0].replace(" ", "").split(",")[1:4])
        N = int(dims["I"]) * int(dims["J"]) * int(dims["K"])
        for c in range(z0 + 2 + N, z0 + 2 + 2 * N):
            L[c] = "  %.15E" % (float(L[c]) + YOFF[name])
        open(p, "w").write("\n".join(L))
    if edit in ("urow", "ux"):
        p = os.path.join(d, "solfile.tec")
        L = open(p).read().split("\n")
        z0 = next(i for i, ln in enumerate(L) if ln.lstrip().startswith("Zone"))
        dims = {o: int(a) for o, a in zip(args, args[1:]) if o in ("--nx", "--ny", "--nz")}
        nx, ny, nz = dims["--nx"], dims["--ny"], dims["--nz"]
        N, C = (nx + 1) * (ny + 1) * (nz + 1), nx * ny * nz
        u0 = z0 + 2 + 3 * N + C          # the U block: the second cell-centred variable
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    c = u0 + i + nx * (j + ny * k)
                    assert abs(float(L[c]) - UG) < 1e-12, L[c]
                    L[c] = "  %.15E" % (U_ROWS[j] if edit == "urow" else ucol(i))
        open(p, "w").write("\n".join(L))
    for f, src in (("phase.txt", "../step-wall-faces/INPUT/phase.txt"),
                   ("properties.dat", "../../infrastructure/two-mat/INPUT/properties.dat")):
        os.symlink(os.path.join("..", "..", src), os.path.join(d, f))
    return tag


def run(tag, dk, legs, law, n, dt, nsteps, order, d0):
    """One stepdrive impact run: per leg (by ID) its outcome, the census, the warnings, the BOOK lines."""
    d = os.path.join(HERE, "OUTPUT", tag)
    os.makedirs(os.path.join(d, "OUTPUT"))
    yo = YOFF.get(dk.split("-")[0], 0.0)
    ini = open(os.path.join(HERE, "input.ini")).read()
    for a, b in (("drag          = NoDrag", "drag          = " + law),
                 ("gas-order      = 1", "gas-order      = %d" % order)):
        assert ini.count(a) == 1, a
        ini = ini.replace(a, b)
    open(os.path.join(d, "input.ini"), "w").write(ini)
    with open(os.path.join(d, "pop.txt"), "w") as f:
        f.write("material group x y z u v w T d N\n")
        for _, _, x0, v0 in legs:
            f.write("A 1 %r %r %r %r %r %r 600.0 %r 1000.0\n" % (x0[0], x0[1] + yo, x0[2], *v0, d0))
    os.symlink(os.path.join("..", "deck-" + dk), os.path.join(d, "INPUT"))
    here = os.getcwd()
    os.chdir(d)
    rc, out, err, log = st.run(DRV, ["impact", n, dt, nsteps, "OUTPUT/end.bin"], "impact", fails=fails)
    os.chdir(here)
    res = {}
    for ln in log:
        w = ln.split()
        if w and w[0] == "IMPACT" and w[1] == "1":
            x = [float(c) for c in w[10:13]]
            res[int(w[4])] = dict(kind="exit", code=int(w[5]), cell=tuple(int(c) for c in w[6:10]),
                                  x=[x[0], x[1] - yo, x[2]], v=[float(c) for c in w[13:16]])
    lg = st.parse_log(log)
    for p in lg["PARCEL"]:
        if p["m"] == 1:
            res[p["ID"]] = dict(kind="end", code=0, x=[p["x"][0], p["x"][1] - yo, p["x"][2]], v=p["v"])
    zero = []
    bins = os.path.join(d, "OUTPUT", "outloc-A.bin")
    if os.path.isfile(bins):
        zero = sorted(int(r["ID"]) for r in ipf.read(bins)[1] if int(r["bc"]) == 0)
    warn = [ln.strip() for ln in out.splitlines() if "no cell holds" in ln]
    return dict(dir=d, res=res, zero=zero, warn=warn, book=lg["BOOK"], free=len(lg["FREE"]), live=len(lg["PARCEL"]),
                src=lg["SRC"])


def straight(faces, x0, v0, dt):
    """The NoDrag closed form: ('exit', code, x, v) or ('end', 0, x, v) of the straight line through x0 at v0 over dt,
    continued through faces between cells and connections, folded by planes, wrapped by the periodic pair."""
    x, v, t = list(x0), list(v0), 0.0
    xhi, ylo, yhi, zlo, zhi = faces
    while True:
        ev = []
        if v[0] > 0:
            ev.append(((LX - x[0]) / v[0], "xhi"))
        if v[0] < 0:
            ev.append((-x[0] / v[0], "xlo"))
        if v[1] < 0:
            ev.append((-x[1] / v[1], "ylo"))
        if v[1] > 0:
            ev.append(((LY - x[1]) / v[1], "yhi"))
        if v[2] < 0:
            ev.append((-x[2] / v[2], "zlo"))
        if v[2] > 0:
            ev.append(((LZ - x[2]) / v[2], "zhi"))
        tc, face = min(ev)
        if t + tc > dt:
            return ("end", 0, [x[k] + v[k] * (dt - t) for k in range(3)], v)
        t += tc
        x = [x[k] + v[k] * tc for k in range(3)]
        rule = {"xhi": xhi, "xlo": 400, "ylo": ylo, "yhi": yhi, "zlo": zlo, "zhi": zhi}[face]
        ax = {"x": 0, "y": 1, "z": 2}[face[0]]
        if rule == "fold":
            v[ax] = -v[ax]
        elif rule == "wrap":
            x[ax] += LY if face == "ylo" else -LY
        else:
            return ("exit", rule, x, v)


def relax(x0, v0, t, tau):
    ug = [UG, 0.0, 0.0]
    x = [x0[k] + ug[k] * t + (v0[k] - ug[k]) * tau * (1.0 - math.exp(-t / tau)) for k in range(3)]
    v = [ug[k] + (v0[k] - ug[k]) * math.exp(-t / tau) for k in range(3)]
    return x, v


def stokes_exact(x0, v0, dt, tau):
    """(t_c, x, v) of the Stokes leg's impact on x = LX, y folded at 0; None without an impact within dt."""
    if relax(x0, v0, dt, tau)[0][0] < LX:
        return None
    lo, hi = 0.0, dt
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if relax(x0, v0, mid, tau)[0][0] < LX else (lo, mid)
    t = 0.5 * (lo + hi)
    x, v = relax(x0, v0, t, tau)
    if x[1] < 0.0:
        x[1], v[1] = -x[1], -v[1]
    return t, x, v


def vnorm(v):
    return math.sqrt(sum(c * c for c in v))


def compare(a, b, label, tx, tv):
    """Two outcomes the same: kind, code, position within tx [m], velocity within tv of |v|."""
    if a is None or b is None:
        fails.append("%s: outcome %s against %s" % (label, a and a["kind"], b and b["kind"]))
        return 0.0, 0.0
    ex = max(abs(a["x"][k] - b["x"][k]) for k in range(3))
    ev = max(abs(a["v"][k] - b["v"][k]) for k in range(3)) / vnorm(b["v"])
    if a["kind"] != b["kind"] or a["code"] != b["code"] or not (ex <= tx and ev <= tv):
        fails.append("%s: %s bc %d (%.6f %.6f %.6f) against %s bc %d (%.6f %.6f %.6f): %.2e m, %.2e of |v|" % (
            label, a["kind"], a["code"], *a["x"], b["kind"], b["code"], *b["x"], ex, ev))
    return ex, ev


def census(r, n, label):
    if r["zero"] or r["warn"] or r["free"] + r["live"] != n or len(r["res"]) != n:
        fails.append("%s census: %d in flight, %d freed, %d outcomes of %d parcels; bc 0 IDs %s; %s" % (
            label, r["live"], r["free"], len(r["res"]), n, r["zero"], r["warn"][:1]))


def wall_cells(zone, yo):
    """Per cell of a wall zone on x = LX (j fastest): (lo, hi) of its (y, z) from the zone's nodes, y less yo."""
    nj, nk = zone["J"], zone["K"]
    y, zz = [c - yo for c in zone["nodes"]["y"]], zone["nodes"]["z"]
    out = []
    for k in range(nk - 1):
        for j in range(nj - 1):
            ns = [j + dj + nj * (k + dk) for dj in (0, 1) for dk in (0, 1)]
            out.append(((min(y[n] for n in ns), min(zz[n] for n in ns)),
                        (max(y[n] for n in ns), max(zz[n] for n in ns))))
    return out


def judge_wall(dk, r, legs, ero):
    models, oka, ng, rhow = ero
    imp = []
    for i, (lab, seq, x0, v0) in enumerate(legs, 1):
        ex = straight(DECKS[dk][2], x0, v0, DT)
        if ex[0] == "exit" and ex[1] == 301:
            p = dict(mat="A", d=D0, N=1000.0)
            vm = vnorm(ex[3])
            alpha = math.asin(min(1.0, abs(ex[3][0]) / vm))
            imp.append((ex[2][1], ex[2][2], ta.parcel_mass(p, RHO), ta.erosion_ratio(models[0], vm, alpha, D0, oka, ng,
                                                                                    rhow)))
    path = os.path.join(r["dir"], "OUTPUT", "wall.tec")
    zones = walltec.read(path)["zones"] if os.path.isfile(path) else []
    want = "B2F2" if dk == "conn" else "B1F2"
    zs = {z["title"]: z for z in zones}
    if sorted(zs) != [want]:
        fails.append("M2 %s wall.tec: zones %r, expected [%r]" % (dk, sorted(zs), want))
        return
    z = zs[want]
    worst = 0.0
    for c, (lo, hi) in enumerate(wall_cells(z, YOFF.get(dk, 0.0))):
        area = (hi[0] - lo[0]) * (hi[1] - lo[1])
        inside = [q for q in imp if lo[0] < q[0] < hi[0] and lo[1] < q[1] < hi[1]]
        for name, w in (("g-A", sum(q[2] for q in inside)), ("g-ero", sum(q[2] * q[3] for q in inside))):
            w /= area * DT
            got = z["cells"][name][c]
            if w != 0.0:
                worst = max(worst, abs(got - w) / abs(w))
            if (w == 0.0 and got != 0.0) or abs(got - w) > 1.0e-12 * abs(w):
                fails.append("M2 %s cell %d %s: %r, expected %r" % (dk, c, name, got, w))
    print("  M2 %s wall.tec: %d impact(s), g-A and g-ero within %.1e" % (dk, len(imp), worst))


def stage_oracle(x0, v0, dt, tau, n):
    """The stage rows of one step with every stage looked up at its mirror image across y = 0 (the gas of the image's
    row), its force mirrored back, the gas books of P_x, P_y; the end state past the plane mirrored."""
    M = n * math.pi / 6.0 * RHO["A"] * DS ** 3
    U = [x0[0], x0[1], M * v0[0], M * v0[1]]
    G = [0.0, 0.0]
    U0, G0 = list(U), list(G)
    for c in st.RK[3]:
        vx, vy = U[2] / M, U[3] / M
        yi = abs(U[1])
        ug = U_ROWS[0 if yi < LY / 2 else 1]
        mir = U[1] < 0.0
        ax, ay = (ug - vx) / tau, -vy / tau
        rate = [vx, vy, M * ax, M * ay]
        dep = [-M * ax, -M * (-ay if mir else ay)]
        U = [U0[i] + c * (U[i] - U0[i] + dt * rate[i]) for i in range(4)]
        G = [G0[i] + c * (G[i] - G0[i] + dt * dep[i]) for i in range(2)]
    if U[1] < 0.0:
        U[1], U[3] = -U[1], -U[3]
    return [U[0], U[1]], [U[2] / M, U[3] / M], G, M * vnorm(v0)


def xstage_oracle(x0, v0, n, order, ny, tau):
    """The stage rows of one step along x on "xrow" (ny cells along y): per stage the gas of the cell holding the stage
    state (order 1) or interpolated between the column centres around it (order 2); the end state, the books of P_x,
    the stages (x, cell, dual column) and the last stage's deposit per cell {(i, j, k): F_x}."""
    dx, dy, dz = LX / NXR, LY / ny, LZ / 2
    M = 1000.0 * math.pi / 6.0 * RHO["A"] * DS ** 3
    U, G = [x0[0], M * v0], 0.0
    U0 = list(U)
    stages, dep = [], {}
    for c in st.RK[n]:
        x, v = U[0], U[1] / M
        i = int(x / dx) + 1
        s = x / dx - 0.5
        D = int(math.floor(s)) + 2
        if order == 1:
            ug = ucol(i - 1)
        else:
            f = s - (D - 2)
            ug = ucol(D - 2) * (1.0 - f) + ucol(D - 1) * f
        F = -M * (ug - v) / tau
        stages.append((x, i, D))
        if order == 1:
            dep = {(i, int(x0[1] / dy) + 1, int(x0[2] / dz) + 1): F}
        else:
            Dj, Dk = int(math.floor(x0[1] / dy - 0.5)) + 2, int(math.floor(x0[2] / dz - 0.5)) + 2
            assert 2 <= D <= NXR and 2 <= Dj <= ny and 2 <= Dk <= 2, (D, Dj, Dk)
            dep = {(a, b, cc): F / 8.0 for a in (D - 1, D) for b in (Dj - 1, Dj) for cc in (Dk - 1, Dk)}
        # every stage state off the faces and the column centres (no tie)
        assert min(abs(x / dx - round(x / dx)), abs(s - round(s))) * dx > 1.0e-4, x
        rate = [v, -F]
        U = [U0[k] + c * (U[k] - U0[k] + DTG * rate[k]) for k in range(2)]
        G = c * (G + DTG * F)
    return U[0], U[1] / M, G, stages, dep, M * abs(v0)


def main():
    global DRV
    DRV = os.path.abspath(sys.argv[1])
    shutil.rmtree(os.path.join(HERE, "OUTPUT"), ignore_errors=True)
    os.makedirs(os.path.join(HERE, "OUTPUT"))
    for name in DECKS:
        deck(name)
        if name in ("plane", "outlet", "corner200", "periodic"):
            deck(name, one=True)
    ero = ta.erosion_constants(os.path.join(HERE, "input.ini"))
    # M1-M4, NoDrag
    for dk, legs in LEGS.items():
        for order in (1, 2):
            r1 = run("%s-o%d" % (dk, order), dk, legs, "NoDrag", 1, DT, 1, order, D0)
            r2 = run("%s-o%d-half" % (dk, order), dk, legs, "NoDrag", 1, DT / 2, 2, order, D0)
            rt = run("%s-twin" % dk, TWIN[dk] + "-1", legs, "NoDrag", 1, DT, 1, 1, D0) if order == 1 else None
            census(r1, len(legs), "M1 %s order %d" % (dk, order))
            census(r2, len(legs), "M3 %s order %d, two half steps" % (dk, order))
            for i, (lab, seq, x0, v0) in enumerate(legs, 1):
                ex = straight(DECKS[dk][2], x0, v0, DT)
                want = dict(kind=ex[0], code=ex[1], x=ex[2], v=ex[3])
                got = r1["res"].get(i)
                e1 = compare(got, want, "M1 %s order %d %s (%s)" % (dk, order, lab, seq), 1.0e-10, 1.0e-12)
                e3 = compare(r2["res"].get(i), got, "M3 %s order %d %s, two half steps" % (dk, order, lab), 1.0e-10,
                             1.0e-12)
                e4 = (compare(got, rt["res"].get(i), "M4 %s %s, one-cell twin" % (dk, lab), 1.0e-10, 1.0e-10)
                      if rt else (float("nan"), float("nan")))
                if got is not None:
                    print("  %s o%d %-3s %-28s %s bc %3d (%.6f %.6f %.6f) v (%.3f %.3f %.3f): closed form %.1e m %.1e;"
                          " half steps %.1e m; twin %.1e m %.1e" % (dk, order, lab, seq, got["kind"], got["code"],
                                                                    *got["x"], *got["v"], *e1, e3[0], *e4))
            if dk != "outlet" and order == 1:
                judge_wall(dk, r1, legs, ero)
    # M4, M5: Stokes on "plane"
    tau = st.RHO * DS * DS / (18.0 * MU)
    ends = {}
    for nsteps in (1, 2):
        rs = run("stokes-%d" % nsteps, "plane", SLEGS, "Stokes", 3, DTS / nsteps, nsteps, 1, DS)
        rt = run("stokes-%d-twin" % nsteps, "plane-1", SLEGS, "Stokes", 3, DTS / nsteps, nsteps, 1, DS)
        census(rs, len(SLEGS), "M4 stokes, %d step(s)" % nsteps)
        for i, (lab, seq, x0, v0) in enumerate(SLEGS, 1):
            got = rs["res"].get(i)
            ends[(nsteps, lab)] = got
            e4 = compare(got, rt["res"].get(i), "M4 stokes %d step(s) %s (%s), one-cell twin" % (nsteps, lab, seq),
                         1.0e-10, 1.0e-10)
            line = "  stokes %d step(s) %-3s %-22s twin %.1e m %.1e of |v|" % (nsteps, lab, seq, *e4)
            ex = stokes_exact(x0, v0, DTS, tau)
            if ex is not None and got is not None and got["kind"] == "exit":
                t, x, v = ex
                h, th = DTS / tau, t / DTS
                slip = vnorm([v0[0] - UG, v0[1], v0[2]])
                bound = 2.0 * slip * h * h * th * (1.0 - th) / 2.0 * abs(UG / v0[0])
                err = vnorm([got["v"][k] - v[k] for k in range(3)])
                line += "; impact v off the exact one by %.3e m/s, %.3f of the bound %.3e" % (err, err / bound, bound)
                if nsteps == 1 and not err <= bound:
                    fails.append("M5 stokes %s: impact velocity off the exact one by %.3e m/s > %.3e" % (lab, err,
                                                                                                         bound))
            print(line)
    # M7: one step against two half steps, the parcels in flight: the 3-stage rows' local error |v - u_g| h^4/24 less
    #     the two half steps' h^4/192, 7/8 of the first
    h = DTS / tau
    for lab, seq, x0, v0 in SLEGS:
        a, b = ends.get((1, lab)), ends.get((2, lab))
        if not (a and b and a["kind"] == "end" and b["kind"] == "end"):
            continue
        lead = vnorm([v0[0] - UG, v0[1], v0[2]]) * 7.0 * h ** 4 / 192.0
        dv = vnorm([a["v"][k] - b["v"][k] for k in range(3)])
        print("  M7 stokes %s (%s): one step against two half steps, end velocities %.3e m/s apart, %.3f of the "
              "leading "
              "term %.3e" % (lab, seq, dv, dv / lead, lead))
        if not dv <= 2.0 * lead:
            fails.append("M7 stokes %s: one step and two half steps %.3e m/s apart > 2 x %.3e" % (lab, dv, lead))
    # M6: the stage lookup past a plane beyond a face between two cells
    lab, seq, x0, v0 = GLEG
    r = run("stage", "stage", [GLEG], "Stokes", 3, DTG, 1, 1, DS)
    census(r, 1, "M6 stage")
    x, v, G, P0 = stage_oracle(x0, v0, DTG, tau, 1000.0)
    got = r["res"].get(1)
    if got is None or got["kind"] != "end" or not r["book"]:
        fails.append("M6 stage: outcome %s, books %s" % (got, r["book"][-1:]))
    else:
        ex = max(abs(got["x"][k] - x[k]) for k in range(2))
        ev = max(abs(got["v"][k] - v[k]) for k in range(2)) / vnorm(v)
        eb = max(abs(r["book"][-1][k] - G[k]) for k in range(2)) / P0
        print("  M6 stage: end (%.9f %.9f) v (%.6f %.6f), oracle (%.9f %.9f) (%.6f %.6f): %.1e m, %.1e of |v|; books "
              "P_x %.6e P_y %.6e, oracle %.6e %.6e: %.1e" % (*got["x"][:2], *got["v"][:2], *x, *v, ex, ev,
                                                             *r["book"][-1][:2], *G, eb))
        if not (ex <= 1.0e-12 and ev <= 1.0e-12 and eb <= 1.0e-9):
            fails.append("M6 stage: end state %.2e m, %.2e of |v|, books %.2e of the start momentum" % (ex, ev, eb))
    # M8: the stage lookup inside the domain, 1 to 4 faces from the step-start cell
    for dk, ny in (("xrow", 2), ("xrow3", 3)):
        for order in (1, 2):
            for n in (2, 3):
                for lab, x0, v0 in KLEGS:
                    leg = (lab, "x", x0, (v0, 0.0, 0.0))
                    r = run("%s-o%d-n%d-%s" % (dk, order, n, lab), dk, [leg], "Stokes", n, DTG, 1, order, DS)
                    tag = "M8 %s o%d n%d %s" % (dk, order, n, lab)
                    census(r, 1, tag)
                    xe, ve, G, sts, dep, P0 = xstage_oracle(x0, v0, n, order, ny, tau)
                    got = r["res"].get(1)
                    far = " ".join("s%d %d face(s)" % (k + 1, abs(c - sts[0][1])) for k, (_, c, _) in enumerate(sts))
                    if got is None or got["kind"] != "end" or not r["book"]:
                        fails.append("%s: outcome %s, books %s" % (tag, got, r["book"][-1:]))
                        continue
                    ex, ev = abs(got["x"][0] - xe), abs(got["v"][0] - ve) / abs(ve)
                    eb = abs(r["book"][-1][0] - G) / P0
                    big = max(abs(f) for f in dep.values())
                    src = {c[1:]: q[0] for c, q in r["src"] if q[0] != 0.0}
                    es = max(abs(src.get(c, 0.0) - dep.get(c, 0.0)) for c in set(src) | set(dep)) / big
                    print("  %s (%s): end %.1e m %.1e of |v|; books %.1e; deposit %.1e in %s" % (
                        tag, far, ex, ev, eb, es, sorted(src)))
                    if not (ex <= 1.0e-12 and ev <= 1.0e-12 and eb <= 1.0e-9):
                        fails.append("%s (%s): end state %.2e m, %.2e of |v|, books %.2e of the start momentum" % (
                            tag, far, ex, ev, eb))
                    if not es <= 1.0e-9:
                        fails.append("%s (%s): the last stage's deposit in cells %s, expected %s (%.2e of the largest)"
                                     % (tag, far, sorted(src), sorted(dep), es))
    if fails:
        for f in fails:
            print("[FAIL] " + f)
        print("[FAIL] %d failures" % len(fails))
        sys.exit(1)
    print("[PASS] step-chord-walk: the end-of-step walk and the stage lookup go on past faces between cells")


main()

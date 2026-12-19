#!/usr/bin/env python3
"""step-reoffer-cell: an offer inside a step rates each parcel on the gas of the cell its stage state lies in.

Deck: a planar 2-D box at rest at 600 K (tools/make_box_case.py --ug 0 --no-inlet --nz 1: 60 x 5 cells of 2.5 mm x
1 cm), its viscosity by column, mu = MU0 (0.5 + 0.1 i) in column i = 0 .. 59. Parcels of 30 um, Stokes drag, NoHeat
(../step-books-ord2/input.ini with the leg's gas order), N 1e4 each, starting at x0 = 10.137 cells, y 0.0237;
`stepdrive reoffer 3 1e-3 1`: one step of three stages at dt 1e-3 and, after its first stage, the offer inside the
step. The stage state is x1 = x0 + dt v0. Under Stokes drag a parcel's rate is a = 18 mu/(rho_p d^2) whatever its
slip, so the offer is closed: r1 / max_c (a_c + sum_j D_cj M_j a_j / (rho V)), a_j from the viscosity of the cell
holding the parcel (tools/step_bound.py's bound; gas order 1: the parcel's own cell, gas order 2: its dual cell's
cells). The step's first offer takes x0, the offer inside the step x1; each equals its closed form to 1e-12.
  S0  v0 0.5 m/s: x1 in the start cell (a control)
  S1  v0 2.5 m/s: x1 one face along +x
  S4  v0 10 m/s: four faces along +x (a larger viscosity: a shorter step)
  U2  v0 -5 m/s: two faces along -x (a smaller viscosity: a longer step)
  P3  two parcels from x0, at rest and at 7.5 m/s: one stays, one three faces along +x (each loads its own cell)
each at gas order 1 and 2.
The drag time `relaxation_time` returns, before the step and after its first stage (`stepdrive midrates 3 1e-3`,
legs T-S0, T-S1, T-S4, T-U2 as S0 .. U2, gas order 1 and 2): rho_p d^2 / (18 mu) of the cell holding x0, then x1,
to 1e-13 (some ten roundings of 1.1e-16 and the viscosity's 16 printed digits: a few 1e-16).
Past a symmetry plane (`midrates`, gas order 1, Schiller-Naumann): the same box with its face y = 0 a symmetry plane
(--sym-face 3), the viscosity by row, MU0 (1 + 0.5 j), the gas velocity (0, -15, 0) in row 0 and (0, 5, 0) above;
one parcel (N 1e3) at x0 = 10.137 cells, v0 = (0, -15, 0), the gas's own velocity in row 0 (no slip: v1 = v0). The
stage state past the plane is rated at its mirror image, (x1, -y1) with (0, 15, 0), in the cell holding it:
a = 0.75 C_D(Re) Re mu / (rho_p d^2), Re = rho |u_g - v| d / mu; drag time 1/a to 1e-13, offer r1 / (F a (1 + M /
(rho V))) to 1e-7 (F the drag factor's table at Re, tools/step_bound.py, as step-offer-drag).
  M-C0  y0 8.7 mm, dt 2e-4: x1 in row 0, no plane (a control)
  M-V0  y0 8.7 mm, dt 1e-3: the image in row 0 (slip 30 m/s; without its velocity's mirror 0)
  M-C1  y0 3 mm, dt 1e-3: the image in row 1 (slip 10 m/s against the crossing point's cell's 0)
Usage: check.py <stepdrive>"""
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import step_tools as st  # noqa: E402
import step_bound as sb  # noqa: E402

D, NP, RHO_P, DT, NST = 3.0e-5, 1.0e4, 2950.0, 1.0e-3, 3
MU0, NX, NY, NZ = 1.8e-5, 60, 5, 1
X0, Y0, Z0 = (10 + 0.137) * 0.15 / NX, 0.0237, 0.025
LEGS = [("S0", [0.5], 0), ("S1", [2.5], 1), ("S4", [10.0], 4), ("U2", [-5.0], 2), ("P3", [0.0, 7.5], 3)]
fails = []
worst = [0.0]
drv = os.path.abspath(sys.argv[1])
ini0 = open(os.path.join(HERE, "..", "step-books-ord2", "input.ini")).read()
assert ini0.count("gas-order      = 2") == 1 and ini0.count("heat-transfer = Stokes") == 1
ini0 = ini0.replace("heat-transfer = Stokes", "heat-transfer = NoHeat")


def mu(i):
    """the viscosity of column i (0-based)"""
    return MU0 * (0.5 + 0.1 * i)


# the deck: the box at rest, MIL and MIT set by column
dk = os.path.join(HERE, "OUTPUT", "deck-mu")
os.makedirs(dk, exist_ok=True)
subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), dk, "--ug", "0",
                "--no-inlet", "--nx", str(NX), "--ny", str(NY), "--nz", str(NZ)], check=True, stdout=subprocess.DEVNULL)
p = os.path.join(dk, "solfile.tec")
L = open(p).read().split("\n")
z0 = next(i for i, ln in enumerate(L) if ln.lstrip().startswith("Zone"))
NN, C = (NX + 1) * (NY + 1) * (NZ + 1), NX * NY * NZ
for var in (6, 10):                    # MIL, MIT: the 7th and 11th cell-centred variables
    v0 = z0 + 2 + 3 * NN + var * C
    for k in range(NZ):
        for j in range(NY):
            for i in range(NX):
                c = v0 + i + NX * (j + NY * k)
                assert abs(float(L[c]) - MU0) < 1e-20, L[c]
                L[c] = "  %.15E" % mu(i)
open(p, "w").write("\n".join(L))
for f in ("phase.txt", "properties.dat"):
    os.symlink(os.path.join("..", "..", "..", "..", "common", f), os.path.join(dk, f))
blk = st.read_solfile(p)
assert all(abs(blk[0]["MIL"][i + NX * j] - mu(i)) <= 1e-15 * mu(i) for j in range(NY) for i in range(NX))
box = sb.box_of(blk)
gas = sb.gas_of(blk)
dx = box.h[0][0]


def column(x):
    i = int(math.floor(x / dx))
    assert 0.1 < x / dx - i < 0.9, x / dx     # off the faces and the dual faces
    return i


def closed(xs, order):
    """r1 / the closed-form bound of parcels at xs (NoHeat: the slip channel)"""
    ps = []
    for x in xs:
        q = sb.parcel(box, (x, Y0, Z0), D, NP, dict(gas, mu=mu(column(x))), rho_p=RHO_P)
        q["b"] = 0.0
        ps.append(q)
    return sb.r1(NST) / sb.bound(box, ps, gas, order)


for order in (1, 2):
    for tag, vs, nf in LEGS:
        lab = "%s o%d" % (tag, order)
        x1 = [X0 + DT * v for v in vs]
        faces = max(abs(column(x) - column(X0)) for x in x1)
        if faces != nf:
            fails.append("%s: the stage state %d faces from the start cell, the leg wants %d" % (lab, faces, nf))
        d = os.path.join(HERE, "OUTPUT", "%s-o%d" % (tag, order))
        os.makedirs(os.path.join(d, "OUTPUT"), exist_ok=True)
        open(os.path.join(d, "input.ini"), "w").write(ini0.replace("gas-order      = 2", "gas-order      = %d" % order))
        open(os.path.join(d, "pop.txt"), "w").write("material x y z u v w T d N\n" + "".join(
            "A %r %r %r  %r 0.0 0.0  600.0 %r %r\n" % (X0, Y0, Z0, v, D, NP) for v in vs))
        os.symlink(os.path.relpath(dk, d), os.path.join(d, "INPUT"))
        here = os.getcwd()
        os.chdir(d)
        rc, out, err, log = st.run(drv, ["reoffer", NST, DT, 1, "OUTPUT/end.bin"], "reoffer", threads=1, fails=fails)
        os.chdir(here)
        if rc != 0:
            continue
        inside = [float(ln.split()[-1]) for ln in out.splitlines() if "offer inside step 1" in ln]
        first = st.parse_log(log)["STEP"][0][1][1]
        if len(inside) != 1:
            fails.append("%s: %d offers inside the step printed" % (lab, len(inside)))
            continue
        for what, got, want in (("first offer", first, closed([X0] * len(vs), order)),
                                ("offer inside the step", inside[0], closed(x1, order))):
            r = st.rel(got, want)
            worst[0] = max(worst[0], r)
            print("  %s %-22s %.16e, closed form %.16e (rel %.2e)" % (lab, what, got, want, r))
            if r > 1e-12:
                fails.append("%s: the %s %.16e, the closed form from the gas of the stage state's cell %.16e "
                             "(ratio %.6f)" % (lab, what, got, want, got / want))
print("  offers against the closed form: largest relative difference %.2e" % worst[0])


def midrates(tag, deck, ini, pop, dt):
    """`stepdrive midrates 3 dt` in OUTPUT/<tag>: {before, inside: (offer, relaxation time)} (None on a failure)"""
    d = os.path.join(HERE, "OUTPUT", tag)
    os.makedirs(os.path.join(d, "OUTPUT"), exist_ok=True)
    open(os.path.join(d, "input.ini"), "w").write(ini)
    open(os.path.join(d, "pop.txt"), "w").write(pop)
    os.symlink(os.path.relpath(deck, d), os.path.join(d, "INPUT"))
    here = os.getcwd()
    os.chdir(d)
    rc, out, err, log = st.run(drv, ["midrates", NST, dt], "midrates", threads=1, fails=fails)
    os.chdir(here)
    got = {}
    for ln in out.splitlines():
        for k in ("before", "inside"):
            if "[stepdrive] %s step 1" % k in ln:
                got[k] = tuple(float(w) for w in ln.split()[-2:])
    if rc != 0 or len(got) != 2:
        fails.append("%s: the driver printed %d of the 2 lines (exit %d)" % (tag, len(got), rc))
        return None
    return got


def judge(lab, what, got, want, tol, wk):
    r = st.rel(got, want)
    wk[0] = max(wk[0], r)
    print("  %s %-34s %.16e, closed form %.16e (rel %.2e)" % (lab, what, got, want, r))
    if r > tol:
        fails.append("%s: the %s %.16e, the closed form %.16e (ratio %.6f)" % (lab, what, got, want, got / want))


# the drag time inside a step: Stokes, the cell of x0 before the step, of x1 after its first stage
wt = [0.0]
for order in (1, 2):
    for tag, vs, nf in LEGS[:4]:
        lab = "T-%s o%d" % (tag, order)
        x1 = X0 + DT * vs[0]
        got = midrates("T-%s-o%d" % (tag, order), dk, ini0.replace("gas-order      = 2", "gas-order      = %d" % order),
                       "material x y z u v w T d N\nA %r %r %r  %r 0.0 0.0  600.0 %r %r\n" % (X0, Y0, Z0, vs[0], D, NP),
                       DT)
        if got is None:
            continue
        judge(lab, "relaxation time before the step", got["before"][1], RHO_P * D * D / (18.0 * mu(column(X0))),
              1e-13, wt)
        judge(lab, "relaxation time inside the step", got["inside"][1], RHO_P * D * D / (18.0 * mu(column(x1))),
              1e-13, wt)
        judge(lab, "offer inside the step", got["inside"][0], closed([x1], order), 1e-12, worst)
print("  relaxation times against the closed form: largest relative difference %.2e" % wt[0])

# past a symmetry plane: the deck, then the legs
VROW, NM, LAW = (-15.0, 5.0, 5.0, 5.0, 5.0), 1.0e3, "Schiller-Naumann"


def mu_row(j):
    """the viscosity of row j (0-based) of the plane deck"""
    return MU0 * (1.0 + 0.5 * j)


dp = os.path.join(HERE, "OUTPUT", "deck-plane")
os.makedirs(dp, exist_ok=True)
subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), dp, "--ug", "0",
                "--no-inlet", "--nx", str(NX), "--ny", str(NY), "--nz", str(NZ), "--sym-face", "3"], check=True,
               stdout=subprocess.DEVNULL)
p = os.path.join(dp, "solfile.tec")
L = open(p).read().split("\n")
z0 = next(i for i, ln in enumerate(L) if ln.lstrip().startswith("Zone"))
for var, val, old in ((2, lambda j: VROW[j], 0.0), (6, mu_row, MU0), (10, mu_row, MU0)):   # V, MIL, MIT
    v0 = z0 + 2 + 3 * NN + var * C
    for k in range(NZ):
        for j in range(NY):
            for i in range(NX):
                c = v0 + i + NX * (j + NY * k)
                assert abs(float(L[c]) - old) < 1e-20, L[c]
                L[c] = "  %.15E" % val(j)
open(p, "w").write("\n".join(L))
for f in ("phase.txt", "properties.dat"):
    os.symlink(os.path.join("..", "..", "..", "..", "common", f), os.path.join(dp, f))
bp = st.read_solfile(p)
assert all(bp[0]["V"][i + NX * j] == VROW[j] and abs(bp[0]["MIL"][i + NX * j] - mu_row(j)) <= 1e-15 * mu_row(j)
           for j in range(NY) for i in range(NX))
dy = box.h[1][0]
assert "300" in open(os.path.join(dp, "bc.txt")).read()
tab = sb.factor_table(LAW)
VOL = dx * dy * box.h[2][0]
MP = NM * math.pi / 6.0 * RHO_P * D ** 3
iniM = ini0.replace("gas-order      = 2", "gas-order      = 1").replace("drag          = Stokes", "drag          = " + LAW)
assert iniM.count(LAW) == 1


def row(y):
    j = int(math.floor(y / dy))
    assert 0.1 < y / dy - j < 0.9, y / dy
    return j


def rated(y, vy):
    """(drag time, offer) of the parcel at (x, y) moving (0, vy, 0) in the cell holding it, gas order 1"""
    j = row(y)
    g = dict(gas, mu=mu_row(j))
    w = abs(VROW[j] - vy)
    a = sb.drag_rate(LAW, D, w, g, rho_p=RHO_P)
    re = max(g["rho"] * w * D / g["mu"], 1e-6)
    return 1.0 / a, sb.r1(NST) / (sb.factor(tab, re) * a * (1.0 + MP / (g["rho"] * VOL)))


wo = [0.0]
for tag, y0, dt in (("M-C0", 0.0087, 2.0e-4), ("M-V0", 0.0087, 1.0e-3), ("M-C1", 0.003, 1.0e-3)):
    y1 = y0 + dt * VROW[0]
    got = midrates(tag, dp, iniM, "material x y z u v w T d N\nA %r %r %r  0.0 %r 0.0  600.0 %r %r\n"
                   % (X0, y0, Z0, VROW[0], D, NM), dt)
    if got is None:
        continue
    t0, o0 = rated(y0, VROW[0])
    t1, o1 = rated(abs(y1), -VROW[0] if y1 < 0 else VROW[0])
    print("  %s: x1 at y %.4f m%s" % (tag, y1, ", past the plane: its image in row %d" % row(-y1) if y1 < 0 else ""))
    judge(tag, "relaxation time before the step", got["before"][1], t0, 1e-13, wt)
    judge(tag, "offer before the step", got["before"][0], o0, 1e-7, wo)
    judge(tag, "relaxation time inside the step", got["inside"][1], t1, 1e-13, wt)
    judge(tag, "offer inside the step", got["inside"][0], o1, 1e-7, wo)
print("  largest relative differences: offers %.2e (Stokes), %.2e (with the factor); drag times %.2e"
      % (worst[0], wo[0], wt[0]))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-reoffer-cell: an offer and the drag time inside a step rate each parcel on the gas of its stage "
      "state's cell")

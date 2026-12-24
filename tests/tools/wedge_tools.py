"""Helpers of the time-accurate wedge cases (tests/coupling/step-wedge*/check.py): the swirl-wedge field of
tools/make_wedge_case.py, the exact motion of a Stokes parcel in it, a replica of the step's rows with each step's end
turned back into the sector, the meridian frame, the gas dual cell of a point, and the deck of a leg (input.ini, the
text population, the INPUT link). Conventions of src/lib (axisDir x, refDir y, binormal z; theta = atan2(z, y);
a fold by n = nint(theta / delta) sectors, half away from zero)."""
import cmath
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inj_tools import leg  # noqa: E402,F401
import step_tools as st  # noqa: E402

U0, OM = 1.0, 0.2                        # make_wedge_case.py's carrier: U = U0, V = 0, W = OM y_c
R0, R1, NR, LX, NX = 0.19, 0.99, 40, 2.0, 200
DX, DR = LX / NX, (R1 - R0) / NR
DELTA = math.radians(1.0)                # the wedge angle (the generator's 1 degree)
CH = math.cos(0.5 * DELTA)
RHO_P, D_P, MU_G, RHO_G = 1800.0, 6.0e-4, 1.8e-5, 1.2   # swirl-wedge's properties.dat density, the parcels' d
TAU = RHO_P * D_P ** 2 / (18.0 * MU_G)   # Stokes drag time [s]
M1 = math.pi / 6.0 * RHO_P * D_P ** 3    # one particle [kg]
CP, T0 = 1250.0, 300.0
RKC = {1: (1.0,), 2: (1.0, 0.5), 3: (1.0, 0.25, 2.0 / 3.0)}

INI = """; a time-accurate run on the swirl-wedge field (tests/standard/swirl-wedge): {what}
[IGLOO-IO]
gas-file        = INPUT/solfile.tec
out-file        = S
particle-format = binary

[IGLOO-Parameters]
population = pop.txt

[IGLOO-Numerics]
gas-order      = {order}
time-accurate  = true
step-tolerance = 5e-3

[IGLOO-Physics]
drag          = {drag}
heat-transfer = NoHeat

[GPB-Phase1]
type = condensed-dispersed
rho  = 1800
cp   = 1250
"""


def nint(a):
    return int(math.copysign(math.floor(abs(a) + 0.5), a))


def rot(v, a):
    """rotateVector(v, x, a)."""
    c, s = math.cos(a), math.sin(a)
    return [v[0], c * v[1] - s * v[2], s * v[1] + c * v[2]]


def theta(p):
    return math.atan2(p[2], p[1])


def fold(x, v):
    """axisymFold: (x, v) turned back by n sectors; (x, v, n)."""
    n = nint(theta(x) / DELTA)
    if n == 0:
        return list(x), list(v), 0
    return rot(x, -n * DELTA), rot(v, -n * DELTA), n


def gas(x):
    """The field the code samples at x: the meridian value at (x, r) turned to x's azimuth, (U0, -OM z, OM y)."""
    return [U0, -OM * x[2], OM * x[1]]


def accel(x, v):
    g = gas(x)
    return [(g[i] - v[i]) / TAU for i in range(3)]


def cyl(x, v):
    """(x, r, theta, u, v_r, w) of a Cartesian state."""
    r = math.hypot(x[1], x[2])
    return x[0], r, theta(x), v[0], (x[1] * v[1] + x[2] * v[2]) / r, (x[1] * v[2] - x[2] * v[1]) / r


def to_meridian(v, p):
    return rot(v, -theta(p))


def exact(x0, v0, t):
    """The exact state at t: u = U0 + (u0 - U0) e^(-t/tau) along x; zeta = y + i z obeys
    zeta'' + zeta'/tau - i OM zeta/tau = 0."""
    e = math.exp(-t / TAU)
    xx = x0[0] + U0 * t + (v0[0] - U0) * TAU * (1.0 - e)
    sq = cmath.sqrt(1.0 / TAU ** 2 + 4j * OM / TAU)
    l1, l2 = (-1.0 / TAU + sq) / 2.0, (-1.0 / TAU - sq) / 2.0
    z0, e0 = complex(x0[1], x0[2]), complex(v0[1], v0[2])
    B = (e0 - l1 * z0) / (l2 - l1)
    A = z0 - B
    z = A * cmath.exp(l1 * t) + B * cmath.exp(l2 * t)
    w = l1 * A * cmath.exp(l1 * t) + l2 * B * cmath.exp(l2 * t)
    return [xx, z.real, z.imag], [U0 + (v0[0] - U0) * e, w.real, w.imag]


def replica(parcels, p, dt, nsteps):
    """The step's rows on parcels [(x0, v0, N)], NoHeat (E's rate M v.a), each step's end folded; the gas's books G
    (the meridian deposit -M toMeridian(a, x_stage), -M v.a). Per step: (t, the parcels' meridian momentum, G, their
    energy, their angular momentum L = sum (x X P)_x, the angular book of a gas that took each torque r M a_theta at
    the parcel's own radius, the bound sum b_k dt M |a_theta| dr_k of a deposit at another radius, dr_k the largest
    distance from the parcel's radius to a geometry cell centre of its dual cell). Returns dict(steps, x, v, M,
    last=[the last stage's input (x, v) per parcel], lastdep=[the last stage's deposit summed over the parcels
    (momentum 3, energy)], folds=[sectors of each step's fold, per parcel and step], L0)."""
    st = []
    for x0, v0, N in parcels:
        M = N * M1
        st.append(dict(M=M, x=list(x0), P=[M * q for q in v0], E=M * (CP * T0 + 0.5 * sum(q * q for q in v0))))
    G = [0.0] * 4
    GL = BD = 0.0
    L0 = sum(s["x"][1] * s["P"][2] - s["x"][2] * s["P"][1] for s in st)
    steps, folds, last = [], [], [None] * len(st)
    t = 0.0
    for _ in range(nsteps):
        G0, GL0, BD0 = list(G), GL, BD
        dep_rows = []
        for ip, s in enumerate(st):
            M = s["M"]
            x0s, P0s, E0s = list(s["x"]), list(s["P"]), s["E"]
            x, P, E = list(x0s), list(P0s), E0s
            rows = []
            for k, c in enumerate(RKC[p], 1):
                v = [q / M for q in P]
                if k == p:
                    last[ip] = (list(x), list(v))
                a = accel(x, v)
                RE = M * sum(v[i] * a[i] for i in range(3))
                tq = M * (x[1] * a[2] - x[2] * a[1])
                r = math.hypot(x[1], x[2])
                xf, _, _ = fold(x, v)
                rc = [y_cell(j) for i, j in geo_cells(*dual_cell(xf[0], xf[1]))]
                rows.append([-M * q for q in to_meridian(a, x)] + [-RE, -tq, abs(tq) / r * max(abs(q - r) for q in rc)])
                xn = [x0s[i] + c * (x[i] - x0s[i] + dt * v[i]) for i in range(3)]
                Pn = [P0s[i] + c * (P[i] - P0s[i] + dt * M * a[i]) for i in range(3)]
                E = E0s + c * (E - E0s + dt * RE)
                x, P = xn, Pn
            n = nint(theta(x) / DELTA)
            if n:
                x, P = rot(x, -n * DELTA), rot(P, -n * DELTA)
            folds.append(abs(n))
            s["x"], s["P"], s["E"] = x, P, E
            dep_rows.append(rows)
        # the books: the parcels' deposits of one stage summed, then the row
        for k, c in enumerate(RKC[p]):
            dep = [sum(r[k][i] for r in dep_rows) for i in range(6)]
            G = [G0[i] + c * (G[i] - G0[i] + dt * dep[i]) for i in range(4)]
            GL = GL0 + c * (GL - GL0 + dt * dep[4])
            BD = BD0 + c * (BD - BD0 + dt * dep[5])
        t += dt
        pm = [0.0, 0.0, 0.0]
        for s in st:
            q = to_meridian(s["P"], s["x"])
            pm = [pm[i] + q[i] for i in range(3)]
        L = sum(s["x"][1] * s["P"][2] - s["x"][2] * s["P"][1] for s in st)
        steps.append((t, pm, list(G), sum(s["E"] for s in st), L, GL, BD))
    lastdep = [sum(r[-1][i] for r in dep_rows) for i in range(4)]
    return dict(steps=steps, x=[s["x"] for s in st], v=[[q / s["M"] for q in s["P"]] for s in st],
                M=[s["M"] for s in st], last=last, lastdep=lastdep, folds=folds, L0=L0)


def inertial(parcels, T, nq=20000):
    """The exact motion's inertial integrals over [0, T] summed over the parcels (Simpson, nq intervals): radial
    int M w^2/r dt, azimuthal int -M v_r w/r dt [kg m/s], the drifts of the meridian-frame momentum of parcels + gas."""
    out = [0.0, 0.0]
    for x0, v0, N in parcels:
        M = N * M1
        f = []
        for k in range(nq + 1):
            _, r, _, u, vr, w = cyl(*exact(x0, v0, T * k / nq))
            f.append((M * w * w / r, -M * vr * w / r))
        for i in range(2):
            out[i] += T / nq / 3.0 * (f[0][i] + f[-1][i] + 4.0 * sum(f[k][i] for k in range(1, nq, 2))
                                      + 2.0 * sum(f[k][i] for k in range(2, nq, 2)))
    return out


def dual_cell(x, y):
    """(i, j) of the gas dual cell holding the x-y point: its nodes the cell centres ((i - 1/2) DX,
    (R0 + (j - 1/2) DR) cos(delta/2))."""
    return int(math.floor(x / DX + 0.5)) + 1, int(math.floor((y / CH - R0) / DR + 0.5)) + 1


def geo_cells(gi, gj, nx=NX, nr=NR):
    """The geometry cells (i, j) a dual cell's deposit goes to (finalizeSRC: its four octants in 2-D)."""
    return sorted((i, j) for i in (gi - 1, gi) for j in (gj - 1, gj) if 1 <= i <= nx and 1 <= j <= nr)


def y_cell(j):
    """The vertex-mean centre's y of cell row j: the y at which the generator sets W = OM y."""
    return (R0 + (j - 0.5) * DR) * CH


def row(y):
    return int((y / CH - R0) // DR) + 1


def tau_sn(slip):
    """relaxation_time under Schiller-Naumann (parcelRates): 1/rt(1), rt(1) = pi/8 Cd(Re_E) d Re_E mu/m."""
    re = max(RHO_G * slip * D_P / MU_G, 1e-6)
    cd = 24.0 / (re + 1e-20) * (1.0 + 0.15 * re ** 0.687)
    return 1.0 / (0.39269908169872415 * cd * D_P * re * MU_G / M1)


def write_leg(dd, what, parcels, drag="Stokes", deck=None, order=2):
    """dd/input.ini, dd/pop.txt (material A, group 1, T0, D_P, N), dd/INPUT -> deck (the case's INPUT), dd/OUTPUT/."""
    os.makedirs(os.path.join(dd, "OUTPUT"), exist_ok=True)
    open(os.path.join(dd, "input.ini"), "w").write(INI.format(what=what, drag=drag, order=order))
    with open(os.path.join(dd, "pop.txt"), "w") as f:
        f.write("material x y z u v w T d N\n")
        for x0, v0, N in parcels:
            f.write("A %s %s %r %r %r\n" % (" ".join("%.17e" % q for q in x0), " ".join("%.17e" % q for q in v0), T0,
                                             D_P, float(N)))
    link = os.path.join(dd, "INPUT")
    if not os.path.lexists(link):
        os.symlink(os.path.abspath(deck or "INPUT"), link)
    return dd


def parse_log(log, tag, fails):
    """step_tools.parse_log and the ANG lines ({step: (parcels, gas)}); a log that does not parse, or whose START,
    STEP, BOOK or SRC lines are not stepdrive's widths, adds a FAIL line and gives an empty parse (START all NaN), so
    that the checks after it fail on counts, never on an exception."""
    try:
        lg = st.parse_log(log)
        lg["ANG"] = {int(w[1]): (float(w[2]), float(w[3])) for w in (ln.split() for ln in log)
                     if len(w) == 4 and w[0] == "ANG"}
        # stepdrive's widths: START n t P0(5), STEP s t off totals(5), BOOK G(4), SRC b i j k q(4)
        if ("START" in lg and len(lg["START"][1]) != 6) or any(len(r) != 7 for _, r in lg["STEP"]) or \
                any(len(b) != 4 for b in lg["BOOK"]) or any(len(q) != 4 for _, q in lg["SRC"]):
            raise ValueError("a START, STEP, BOOK or SRC line of the wrong length")
    except (ValueError, IndexError, KeyError) as exc:
        fails.append("%s: the step log does not parse: %s" % (tag, exc))
        lg = {"STEP": [], "BOOK": [], "PARCEL": [], "FREE": [], "SRC": [], "OFFER": {}, "POP": {}, "ANG": {}}
    lg.setdefault("START", (0, [float("nan")] * 6))
    return lg


def retag(path, face, old, new):
    """path/bc.txt with every record `b <face> m n 1 <old>` given the code new; returns how many."""
    out, n = [], 0
    for ln in open(os.path.join(path, "bc.txt")).read().split("\n"):
        w = ln.split()
        if len(w) == 6 and w[1] == str(face) and w[5] == str(old):
            ln = ln[:-3] + "%3d" % new
            n += 1
        out.append(ln)
    open(os.path.join(path, "bc.txt"), "w").write("\n".join(out))
    return n


def inlet403(path, payload):
    """path/bc.txt with every face-1 record (`b 1 m n 1 400`) a 403 cell followed by the payload line."""
    out = []
    for ln in open(os.path.join(path, "bc.txt")).read().split("\n"):
        w = ln.split()
        if len(w) == 6 and w[1] == "1" and w[5] == "400":
            out.append(ln[:-3] + "403")
            out.append(payload)
        else:
            out.append(ln)
    open(os.path.join(path, "bc.txt"), "w").write("\n".join(out))

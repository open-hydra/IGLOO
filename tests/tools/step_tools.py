"""Helpers of the time-accurate step cases (tests/coupling/step-*/check.py): run the driver tests/support/stepdrive,
read its step log, decode the binary population file (layout of src/lib/IGLOO_Mod_Population.f90 writePopulation)."""
import os
import shutil
import struct
import subprocess

RHO, CP = 2950.0, 1250.0          # tests/common/properties.dat: constant density and c_p, enthalpy = c_p T
PI = 3.141592653589793
MU, KG, TG = 1.8e-5, 0.026, 600.0  # deck A's gas (tests/tools/make_box_case.py defaults), at rest


def tau(d):
    """Stokes drag time [s] of a parcel of diameter d in deck A's gas."""
    return RHO * d * d / (18.0 * MU)


def tau_T(d):
    """Thermal time [s] at Nu = 2 in deck A's gas."""
    return RHO * CP * d * d / (12.0 * KG)


def amp(p, z):
    """One step of the p-stage Shu-Osher row on dU/dt = -U/tau, z = dt/tau: the Taylor polynomial of exp(-z), order p."""
    s, t = 0.0, 1.0
    for j in range(p + 1):
        s += t
        t *= -z / (j + 1)
    return s


def mass(d, n):
    return n * PI / 6.0 * RHO * d ** 3


RK = {1: (1.0,), 2: (1.0, 0.5), 3: (1.0, 0.25, 2.0 / 3.0)}


def mirror_leg(p, dt, ns, x0, v0, d, n, ly, mirror_lookup=True):
    """One parcel in deck A's gas (at rest, T = T_g, Stokes drag) below a symmetry plane at y = ly, stepped with the
    p-stage rows: a stage state past the plane sees the gas of its mirror image and deposits the mirrored force; at
    the end of a step a state past the plane takes its mirror image. The gas's books follow the same rows.
    Returns the state (x, y, P_x, P_y, E), the gas's books (P_x, P_y, E) and the start totals (P_x, P_y, E)."""
    tq = tau(d)
    M = mass(d, n)
    U = [x0[0], x0[1], M * v0[0], M * v0[1], M * (CP * TG + 0.5 * (v0[0] ** 2 + v0[1] ** 2))]
    G = [0.0, 0.0, 0.0]
    P0 = (U[2], U[3], U[4])
    for _ in range(ns):
        U0, G0 = list(U), list(G)
        for c in RK[p]:
            vx, vy = U[2] / M, U[3] / M
            mir = mirror_lookup and U[1] > ly
            ax, ay = -vx / tq, -vy / tq
            alx, aly = ax, (-ay if mir else ay)
            RE = M * (vx * ax + vy * ay)
            rate = [vx, vy, M * ax, M * ay, RE]
            dep = [-M * alx, -M * aly, -RE]
            U = [U0[i] + c * (U[i] - U0[i] + dt * rate[i]) for i in range(5)]
            G = [G0[i] + c * (G[i] - G0[i] + dt * dep[i]) for i in range(3)]
        if U[1] > ly:
            U[1] = 2 * ly - U[1]
            U[3] = -U[3]
    return U, G, P0


def run(drv, args, tag, threads=None, expect_rc=0, fails=None):
    """Run the driver in the case directory; keep its stdout, stderr and step log as OUTPUT/<tag>.{out,err,log}."""
    env = dict(os.environ)
    if threads is not None:
        env["OMP_NUM_THREADS"] = str(threads)
    p = subprocess.run([drv] + [str(a) for a in args], stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    out, err = p.stdout.decode(errors="replace"), p.stderr.decode(errors="replace")
    open(os.path.join("OUTPUT", tag + ".out"), "w").write(out)
    open(os.path.join("OUTPUT", tag + ".err"), "w").write(err)
    log = []
    if os.path.isfile(os.path.join("OUTPUT", "step-log.txt")):
        shutil.copy(os.path.join("OUTPUT", "step-log.txt"), os.path.join("OUTPUT", tag + ".log"))
        log = open(os.path.join("OUTPUT", "step-log.txt")).read().splitlines()
    if expect_rc is not None and p.returncode != expect_rc and fails is not None:
        fails.append("%s: the driver exited %d (expected %d): %s" % (tag, p.returncode, expect_rc,
                                                                     (err.strip().splitlines() or [""])[-1]))
    return p.returncode, out, err, log


def parse_log(lines):
    """The step log as a dict: START, STEP, BOOK, TAU, PARCEL, FREE, SRC, OFFERED, OFFER, POP."""
    d = {"STEP": [], "BOOK": [], "PARCEL": [], "FREE": [], "SRC": [], "OFFER": {}, "POP": {}}
    for ln in lines:
        w = ln.split()
        if not w:
            continue
        k = w[0]
        if k == "START":
            d["START"] = (int(w[1]), [float(x) for x in w[2:]])
        elif k == "STEP":
            d["STEP"].append((int(w[1]), [float(x) for x in w[2:]]))
        elif k == "BOOK":
            d["BOOK"].append([float(x) for x in w[1:]])
        elif k == "TAU":
            d["TAU"] = float(w[1])
        elif k == "PARCEL":
            m, g, ip, pid, b = (int(x) for x in w[1:6])
            r = [float(x) for x in w[6:]]
            d["PARCEL"].append(dict(m=m, g=g, slot=ip, ID=pid, block=b, x=r[0:3], v=r[3:6], T=r[6], age=r[7],
                                    d=r[8]))
        elif k == "FREE":
            d["FREE"].append(tuple(int(x) for x in w[1:5]))
        elif k == "SRC":
            d["SRC"].append((tuple(int(x) for x in w[1:5]), [float(x) for x in w[5:9]]))
        elif k == "OFFERED":
            d["OFFERED"] = [float(x) for x in w[1:]]
        elif k == "OFFER":
            tag = w[1]
            d["OFFER"][tag] = ln.split("|", 1)[1].rsplit("|", 1)[0]
        elif k == "POP":
            d["POP"][w[1]] = w[2]
    return d


def decode_pop(path):
    """The binary population file: version, time, [(material, [(lastID, [slot, ...]) per group])]; a slot's off is its
    byte offset (ID int32 at off, the cell (block, i, j, k) int32 at off + 4, the position real64 at off + 68)."""
    b = open(path, "rb").read()
    if b[:8] != b"IGLOOPOP":
        raise ValueError("%s: no IGLOOPOP magic" % path)
    o = 8
    ver, = struct.unpack_from("<i", b, o); o += 4
    t, = struct.unpack_from("<d", b, o); o += 8
    nmat, = struct.unpack_from("<i", b, o); o += 4
    mats = []
    for _ in range(nmat):
        n, = struct.unpack_from("<i", b, o); o += 4
        name = b[o:o + n].decode(); o += n
        ng, = struct.unpack_from("<i", b, o); o += 4
        groups = []
        for _ in range(ng):
            last, ns = struct.unpack_from("<ii", b, o); o += 8
            slots = []
            for _ in range(ns):
                v = struct.unpack_from("<5iq12d", b, o)
                slots.append(dict(ID=v[0], i=list(v[1:5]), rng=v[5], time=v[6], N=v[7], M=v[8], m=v[9], d=v[10],
                                  U=list(v[11:18]), off=o))
                o += 124
            groups.append((last, slots))
        mats.append((name, groups))
    if o != len(b):
        raise ValueError("%s: %d bytes past the last slot" % (path, len(b) - o))
    return ver, t, mats


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)

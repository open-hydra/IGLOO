#!/usr/bin/env python3
"""Independent oracle for the TRANSLATIONAL PERIODIC (bcdef 201) e2e case.

Physics is the standard/body-force decoupling (kV=kT=1, Stokes exact-linear drag,
transverse g_y) with g_y = -8000 so each particle drifts ~2.8 box heights while
crossing the domain; faces 3/4 (y-min/y-max) are a 201 periodic pair.

What 201 must do (obj_particles.updateCell -> periodicTransport): translate the
exiting particle by T = partner_face_center - exit_face_center = +-Ly*yhat with
VELOCITY UNCHANGED, then relocate it in the block. Gates:

  1. v_y(x) follows the anchored closed form v = v_inf + (v_a - v_inf)e^{-(x-x_a)/L}
     across ALL wraps -- velocity mangling at any transport breaks the exponential;
  2. y(x) equals the unwrapped closed form MODULO Ly (the transport is an exact
     +-Ly translation; any drift or reflection shows up as a modular residual);
  3. every particle wraps >= MIN_WRAPS times (non-vacuous) and exits at x = Lx;
  4. u == u_g, w == 0, T == T_g decoupling guards hold through the transports;
  5. (S-P) the field mollifier crosses the periodic faces: a run with `mollify = off` smoothed here
     (8 passes of the [1/4, 1/2, 1/4] filter, zero flux in x and z, periodic in y, the box's uniform
     volumes) equals the smoothed run's source.tec field by field to 1e-12 of the field's scale --
     (a) this case against its unsmoothed sibling (ref-raw/); (b) the pair again with only face 1's
     first row injecting (ref-row/, ref-row-raw/). The case's parcels start one cell apart, so its
     deposits are uniform in y to ~1e-6; (b)'s are not, and there the same passes with zero flux in y
     must differ by more than 1e-6 (the periodic faces carry a flux the gate can see).
  6. (G3) one trajectory zone per parcel image: a parcel's images numbered 0, 1, 2, ..., a wrap at every image
     boundary and none inside an image -- in this run (the crossing cadence) and in a sibling with print-ds = 2e-3
     and out-time = on (ref-ds/), where each image ends on its exit row on a y face and the next starts on the
     partner face, Ly away, at the same time with the same state.
  7. (G4) print-dcell's cadence across the wraps, a wrap one crossing at either gas order: this run's rows are the
     injection, every analytic crossing of a geometry face in order -- x = m dx and y = n dy, each wrap (y = -k Ly
     unwrapped) one of them -- and the stop; at gas order 2 (ref-o2-dcell1/) the crossings are the dual faces
     x = (m - 1/2) dx and y = (n - 1/2) dy, the wraps, and the geometry x faces crossed while the dual cell is a
     boundary one in y. With print-dcell 2 and 3 (ref-o1-dcell2/3/, ref-o2-dcell2/3/) a parcel's rows are its
     print-dcell 1 rows' injection, every 2nd (3rd) crossing row and stop, every column alike.
"""
import math
import os
import re
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import datcols  # noqa: E402

TRAJ   = "OUTPUT/trajectories-A.dat"
OUTLOC = "OUTPUT/outloc-A.dat"
SOURCE = "OUTPUT/source.tec"
IGLOO  = os.environ.get("IGLOO_EXE",
                        os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "bin", "IGLOO")))

# ---- known test inputs (SI). NOT read from production output. ----------------
RHO_P = 2950.0
D_P   = 1.189e-5
MU    = 1.8e-5
U_G   = 10.0
G_Y   = -8000.0
LY    = 0.05
LX    = 0.15
T_G   = 600.0

TAU   = RHO_P * D_P**2 / (18.0 * MU)     # 1.287e-3 s
L     = U_G * TAU                        # 12.87 mm
V_INF = G_Y * TAU                        # -10.30 m/s

# ---- error model --------------------------------------------------------------
HALF_ULP  = 0.5e-6
INT_FLOOR = 1.0e-8
V_BAND    = 1.0e-3      # exclude the v ~= v_inf saturation band (F12.6-unresolved)
TOL_Y     = 5.0e-6      # modular y residual [m]: measured 5e-7 (anchor truncation + print ULPs)
MIN_PTS   = 5
N_GOOD    = 20
MIN_WRAPS = 2
TOL_U     = 1.0e-4
TOL_W     = 1.0e-6
TOL_T_REL = 1.0e-3
X_EXIT    = 0.14
THETA     = 0.25        # the mollifier's per-sweep coefficient
NPASS     = 8           # its default number of passes
TOL_FIELD = 1.0e-12     # scale-relative, compare_tec.py's rule
MIN_SEEN  = 1.0e-6      # periodic vs zero-flux smoothing: the gate's non-vacuity floor
MOLLIFY_LINE = "Field mollification ON: 8 binomial pass(es)"
DS_SIBLING = "print-ds = 2.0e-3\nout-time = on"   # G3's sibling: the parcel rule, the time on every row
FACE_TOL  = 0.5e-6      # a row on a y face: half the F12.6 quantum
WRAP_TOL  = 1.0e-6      # |dy| = Ly within the F12.6 quantum
TOL_CROSS = 5.0e-6      # a crossing row's x and unwrapped y against the analytic crossing [m]: measured 5.1e-7


def zone_images(lab, path, faces):
    """G3: one zone per parcel image (datcols.parcel_zones), a parcel's images numbered 0, 1, 2, ..., a wrap (a y
    jump of more than Ly/2 between consecutive rows) at every image boundary and none inside an image. With faces
    (the parcel rule's wrap rows): each image's last row on a y face, the next image's first row on the partner face
    Ly away, every other column (t included) printed alike."""
    try:
        zs = datcols.parcel_zones(path)
    except (OSError, ValueError) as e:
        print(f"[FAIL] G3 {lab}: {e}")
        return 1
    par = {}
    for z in zs:
        par.setdefault((z["group"], z["id"]), []).append(z)
    inner = jumps = numbering = off = 0
    for zl in par.values():
        numbering += [z["image"] for z in zl] != list(range(len(zl)))
        inner += sum(abs(b["Y"] - a["Y"]) > 0.5 * LY for z in zl for a, b in zip(z["rows"], z["rows"][1:]))
        for za, zb in zip(zl, zl[1:]):
            p, q = za["rows"][-1], zb["rows"][0]
            jumps += abs(q["Y"] - p["Y"]) > 0.5 * LY
            off += faces and not (min(abs(p["Y"]), abs(p["Y"] - LY)) <= FACE_TOL
                                  and abs(abs(q["Y"] - p["Y"]) - LY) <= WRAP_TOL
                                  and all(p[k] == q[k] for k in p if k != "Y"))
    nb = len(zs) - len(par)
    ok = not inner and not numbering and not off and jumps == nb >= MIN_WRAPS * len(par)
    print(f"G3 {lab}: {len(par)} parcels in {len(zs)} zones, a wrap at {jumps} of the {nb} image boundaries and "
          f"{inner} inside an image, images numbered 0, 1, ... in {len(par) - numbering} parcels"
          + (f"; {nb - off} boundaries from an exit row on a y face to the partner face, Ly away, the other "
             f"columns alike" if faces else "") + f"  {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def load(path):
    parts = {}
    with open(path) as f:
        for line in f:
            c = line.split()
            if len(c) < 10:
                continue
            try:
                x, y, z, u, v, w, T, dp = (float(c[i]) for i in range(8))
                pid = int(c[9])
            except ValueError:
                continue
            parts.setdefault(pid, []).append((x, y, u, v, w, T))
    return parts


def read_cells(path):
    """One-zone BLOCK-packed source.tec: cells (ni, nj, nk) and {cell variable: values, i fastest}."""
    txt = open(path).read()
    names = re.search(r"VARIABLES\s*=(.*?)\n", txt).group(1).split()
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
        raise ValueError(f"{path}: {len(vals)} values, the layout needs {pos}")
    return I - 1, J - 1, K - 1, cells


def smooth(q, ni, nj, nk, periodic):
    """NPASS passes of the conservative binomial filter on uniform volumes, sweeps in x, y and (3D) z;
    zero flux at every face but y's when periodic (the first and last rows are then neighbours)."""
    q = list(q)
    idx = lambda i, j, k: (k * nj + j) * ni + i
    dirs = [(1, 0, 0), (0, 1, 0)] + ([(0, 0, 1)] if nk > 1 else [])
    for _ in range(NPASS):
        for d in dirs:
            new = [0.0] * len(q)
            for k in range(nk):
                for j in range(nj):
                    for i in range(ni):
                        c, phi = idx(i, j, k), 0.0
                        for s in (1, -1):
                            ii, jj, kk = i + s * d[0], j + s * d[1], k + s * d[2]
                            if d[1] and periodic:
                                jj %= nj
                            if 0 <= ii < ni and 0 <= jj < nj and 0 <= kk < nk:
                                phi += THETA * (q[idx(ii, jj, kk)] - q[c])
                        new[c] = q[c] + phi
            q = new
    return q


def row_bc(src, dst):
    """The case's bc.txt with every face-1 inlet record but the first row's (j = 1) rewritten as a
    header-only 400; returns the number of 401 records kept. Box-fixture headers: b face m n 1 code."""
    lines = open(src).read().split("\n")
    out, i, kept = [], 0, 0
    while i < len(lines):
        t = lines[i].split()
        if len(t) != 6:
            out.append(lines[i]); i += 1
            continue
        code = int(t[5])
        npay = 1 if code in (101, 201, 401, 402, 403) else 0
        if code == 401 and int(t[1]) == 1 and int(t[2]) != 1:
            out.append("   " + "".join(f"{int(x):6d}" for x in t[:5]) + f"{400:6d}")
        else:
            kept += code == 401
            out.extend(lines[i:i + 1 + npay])
        i += 1 + npay
    open(dst, "w").write("\n".join(out))
    return kept


def sibling(name, extra_ini, row_only, drop=(), section="[IGLOO-Numerics]"):
    """This case run again into <name>/ with extra_ini in section (or extra_ini a {section: text} dict) and the
    keys in drop removed; with row_only only face 1's first row injects. Returns (dir, exit code)."""
    case = os.getcwd()
    d = os.path.join(case, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, "OUTPUT"))
    if row_only:
        os.makedirs(os.path.join(d, "INPUT"))
        for f in os.listdir(os.path.join(case, "INPUT")):
            if f != "bc.txt":
                os.symlink(os.path.join(case, "INPUT", f), os.path.join(d, "INPUT", f))
        row_bc(os.path.join(case, "INPUT", "bc.txt"), os.path.join(d, "INPUT", "bc.txt"))
    else:
        os.symlink(os.path.join(case, "INPUT"), os.path.join(d, "INPUT"))
    ini = open(os.path.join(case, "input.ini")).read()
    ini = "\n".join(ln for ln in ini.split("\n") if ln.split("=")[0].strip() not in drop)
    adds = extra_ini if isinstance(extra_ini, dict) else ({section: extra_ini} if extra_ini else {})
    for sec, text in adds.items():
        ini = ini.replace(sec + "\n", sec + "\n" + text + "\n", 1)
    open(os.path.join(d, "input.ini"), "w").write(ini)
    with open(os.path.join(d, "run_out.txt"), "w") as out, open(os.path.join(d, "run_err.txt"), "w") as err:
        code = subprocess.run([IGLOO], cwd=d, stdout=out, stderr=err).returncode
    return d, code


def compare_smoothed(lab, smoothed_dir, raw_dir, need_seen):
    """The smoothed run's source.tec against the raw run's smoothed here with the periodic pair joined,
    field by field; with need_seen the zero-flux smoothing must differ by more than MIN_SEEN."""
    if MOLLIFY_LINE not in open(os.path.join(smoothed_dir, "run_out.txt")).read():
        print(f"[FAIL] S-P {lab}: run_out.txt does not report '{MOLLIFY_LINE}'")
        return 1
    ni, nj, nk, got = read_cells(os.path.join(smoothed_dir, SOURCE))
    rni, rnj, rnk, raw = read_cells(os.path.join(raw_dir, SOURCE))
    if (ni, nj, nk) != (rni, rnj, rnk) or set(got) != set(raw):
        print(f"[FAIL] S-P {lab}: the unsmoothed run's source.tec has another layout")
        return 1
    rc, seen = 0, 0.0
    for name in got:
        per = smooth(raw[name], ni, nj, nk, True)
        zf = smooth(raw[name], ni, nj, nk, False)
        scale = max(abs(v) for v in got[name])
        if scale == 0.0:
            ok = all(v == 0.0 for v in per)
            print(f"S-P {lab} {name}: zero field, oracle zero  {'PASS' if ok else 'FAIL'}")
            rc |= 0 if ok else 1
            continue
        err = max(abs(a - b) for a, b in zip(got[name], per)) / scale
        dzf = max(abs(a - b) for a, b in zip(zf, per)) / scale
        seen = max(seen, dzf)
        verdict = "PASS" if err <= TOL_FIELD else "FAIL"
        print(f"S-P {lab} {name}: against the periodic smoothing {err:.3e} of the field scale (tol {TOL_FIELD:.0e}); "
              f"zero-flux smoothing differs by {dzf:.3e}  {verdict}")
        rc |= 0 if err <= TOL_FIELD else 1
    if need_seen and seen <= MIN_SEEN:
        print(f"[FAIL] S-P {lab}: periodic and zero-flux smoothing differ by {seen:.3e} <= {MIN_SEEN:.0e} -- blind")
        rc = 1
    return rc


def smoothing_gate():
    """S-P: (a) this run against its unsmoothed sibling (ref-raw/) smoothed here; (b) the same pair with
    only face 1's first row injecting (ref-row/, ref-row-raw/), whose deposits are not uniform in y. The
    case's own deposits are uniform in y to ~1e-6 (its parcels start one cell apart): (a) checks the
    artefact itself, (b) carries the non-vacuity floor."""
    rc = 0
    raw, code = sibling("ref-raw", "mollify = off", False)
    if code != 0:
        print(f"[FAIL] S-P the unsmoothed run exited {code}")
        return 1
    rc |= compare_smoothed("case", ".", raw, False)
    row, code = sibling("ref-row", "", True)
    rowraw, code2 = sibling("ref-row-raw", "mollify = off", True)
    if code != 0 or code2 != 0:
        print(f"[FAIL] S-P the first-row runs exited {code}, {code2}")
        return 1
    rc |= compare_smoothed("first row", row, rowraw, True)
    return rc


def unwrapped_y(x, x0, y0, va):
    """The closed form's y at x, unwrapped (gates 1-2: u = u_g, Stokes relaxation to v_inf from v_a at x0)."""
    dt = (x - x0) / U_G
    return y0 + V_INF * dt + (va - V_INF) * TAU * (1.0 - math.exp(-dt / TAU))


def gas_box(path="INPUT/solfile.tec"):
    """The gas file's box: cells (nx, ny, nz) from its zone line, extents (lx, ly, lz) from its X, Y, Z node blocks."""
    txt = open(path).read()
    ni, nj, nk = (int(v) for v in re.search(r"\bI\s*=\s*(\d+)\s*,\s*J\s*=\s*(\d+)\s*,\s*K\s*=\s*(\d+)", txt).groups())
    n = ni * nj * nk
    vals = [float(v) for v in txt[txt.index("CELLCENTERED"):].split("\n", 1)[1].split(None, 3 * n)[:3 * n]]
    ext = [max(vals[c * n:(c + 1) * n]) - min(vals[c * n:(c + 1) * n]) for c in range(3)]
    return (ni - 1, nj - 1, nk - 1), ext


def crossings(order, box, x0, y0, va):
    """A parcel's crossings in time order, [(x, unwrapped y)]: y falls monotonically (v from v_a = 0 to v_inf < 0),
    so bisection gives a y face's x. Order 1: the geometry faces x = m dx, y = n dy (a wrap, y = -k Ly, one of
    them). Order 2: the dual faces x = (m - 1/2) dx, y = (n - 1/2) dy, the wraps, and the geometry faces crossed
    while the dual cell is a boundary one (the geometry containment runs there): an x face within dy/2 of a y face,
    a y face within dx/2 of the inlet or the outlet."""
    (nx, ny, _), (lx, ly, _) = box
    dx, dy = lx / nx, ly / ny
    yend = unwrapped_y(LX, x0, y0, va)

    def x_at(yf):
        lo, hi = x0, LX
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if unwrapped_y(mid, x0, y0, va) > yf else (lo, mid)
        return 0.5 * (lo + hi)

    geo_y = [n * dy for n in range(math.ceil(yend / dy), math.floor(y0 / dy) + 1) if yend < n * dy < y0 - 1e-12]
    if order == 1:
        ev = [(m * dx, unwrapped_y(m * dx, x0, y0, va)) for m in range(1, nx)]
        ev += [(x_at(yf), yf) for yf in geo_y]
    else:
        ev = [((m - 0.5) * dx, unwrapped_y((m - 0.5) * dx, x0, y0, va)) for m in range(1, nx + 1)]
        dual_y = [(n - 0.5) * dy for n in range(math.ceil(yend / dy + 0.5), math.floor(y0 / dy + 0.5) + 1)]
        ev += [(x_at(yf), yf) for yf in dual_y if yend < yf < y0 - 1e-12]
        for yf in geo_y:
            x, wrap = x_at(yf), abs(yf / LY - round(yf / LY)) < 1e-9
            if wrap or x < 0.5 * dx or x > lx - 0.5 * dx:
                ev.append((x, yf))
        for m in range(1, nx):
            y = unwrapped_y(m * dx, x0, y0, va)
            if min(y % LY, LY - y % LY) < 0.5 * dy:
                ev.append((m * dx, y))
    return sorted(ev)


def match_rows(inner, ev):
    """The rows against the crossings in order, (ok, worst offset, near pairs): count equal, each row's x and
    unwrapped y within TOL_CROSS of its crossing; crossings closer than 2 TOL_CROSS are a group, matched in any
    order (the solver may meet them either way round)."""
    if len(inner) != len(ev):
        return False, 0.0, 0
    worst, near, k = 0.0, 0, 0
    while k < len(ev):
        j = k + 1
        while j < len(ev) and ev[j][0] - ev[j - 1][0] < 2 * TOL_CROSS:
            j += 1
        near += j - k - 1
        for img, r in inner[k:j]:
            off = min(max(abs(r["X"] - xc), abs(r["Y"] - img * LY - yc)) for xc, yc in ev[k:j])
            worst = max(worst, off)
            if off > TOL_CROSS:
                return False, worst, near
        k = j
    return True, worst, near


def parcel_rows(path):
    """{ID: [(image, row), ...]}, a parcel's images concatenated in order."""
    out = {}
    for z in datcols.parcel_zones(path):
        out.setdefault(z["id"], []).extend((z["image"], r) for r in z["rows"])
    return out


def cadence_gate():
    """G4: print-dcell's cadence across the wraps at gas order 1 (this run when it is gas order 1 at print-dcell 1,
    ref-o1-dcell2/3) and 2 (ref-o2-dcell1/2/3), on the case's own box (its gas file). The print-dcell 1 rows against
    the analytic crossings (count exact, x and unwrapped y within TOL_CROSS; crossings closer than 2 TOL_CROSS
    matched in either order, match_rows). At gas order 2 on a box several cells deep in z,
    the parcels of the first and last z rows are left out: they lie on a dual face, and which dual cell they get (a
    boundary one or not) is the face rule's lower-index choice, which crossings() does not model (a one-layer box
    ignores z); every injection point lies on a dual y face with no velocity across it, so the face rule keeps the
    parcel in the lower dual cell and a crossing row at the injection is a defect (counted, refused). With
    print-dcell N a parcel's rows are its print-dcell 1
    rows' first, every N-th interior row and last, every column and image alike."""
    rc = 0
    box = gas_box()
    (nx, ny, nz), (lx, ly, lz) = box
    if abs(lx - LX) > 1e-12 or abs(ly - LY) > 1e-12:
        print(f"[FAIL] G4 the gas file's box is {lx} x {ly} m, the closed form's {LX} x {LY} m")
        return 1
    dx, dz = lx / nx, lz / nz
    ini = {ln.split("=")[0].strip(): ln.split("=", 1)[1].strip() for ln in open("input.ini") if "=" in ln}
    own = ini.get("gas-order") == "1" and ini.get("print-dcell") == "1"
    for order in (1, 2):
        runs = {}
        for n in (1, 2, 3):
            if order == 1 and n == 1 and own:
                runs[n] = parcel_rows(TRAJ)
                continue
            d, code = sibling(f"ref-o{order}-dcell{n}",
                              {"[IGLOO-IO]": f"print-dcell = {n}", "[IGLOO-Numerics]": f"gas-order    = {order}"},
                              False, ("print-dcell", "gas-order"))
            if code != 0:
                print(f"[FAIL] G4 gas order {order} print-dcell {n}: the run exited {code}")
                return 1
            runs[n] = parcel_rows(os.path.join(d, TRAJ))
        one = runs[1]
        wraps = sum(max(i for i, _ in rows) for rows in one.values())
        held = good = ties = near = 0
        worst = 0.0
        for pid, rows in sorted(one.items()):
            x0, y0, z0, va = (rows[0][1][k] for k in ("X", "Y", "Z", "V"))
            if order == 2 and nz > 1 and not dz < z0 < lz - dz:
                continue
            held += 1
            ev = crossings(order, box, x0, y0, va)
            inner = rows[1:-1]
            if (order == 2 and inner and inner[0][1]["X"] - x0 < 0.25 * dx
                    and not (ev and ev[0][0] - x0 < 0.25 * dx)):
                inner, ties = inner[1:], ties + 1
            ok, off, nr = match_rows(inner, ev)
            worst, near = max(worst, off), near + nr
            good += ok
            if not ok:
                print(f"  G4 gas order {order} ID {pid}: {len(inner)} crossing rows, {len(ev)} analytic crossings")
        ok = good == held > 0 and wraps > 0 and ties == 0
        tie = f"; {ties} with a crossing row at the injection (none allowed)" if order == 2 else ""
        print(f"G4 gas order {order} print-dcell 1: {wraps} wraps; {good} of {held} parcels' rows between the "
              f"injection and the stop are the analytic crossings, a wrap one of them (worst offset {worst:.2e} m "
              f"<= {TOL_CROSS:.0e}; {near} pairs closer than {2 * TOL_CROSS:.0e} m){tie}  {'PASS' if ok else 'FAIL'}")
        rc |= not ok
        for n, nth in ((2, "2nd"), (3, "3rd")):
            bad = []
            for pid, rows in sorted(one.items()):
                exp, got = [rows[0]] + rows[1:-1][n - 1::n] + [rows[-1]], runs[n].get(pid, [])
                if exp != got:
                    k = next((i for i, (a, b) in enumerate(zip(exp, got)) if a != b), min(len(exp), len(got)))
                    bad.append((pid, len(exp), len(got), k, exp[k:k + 1], got[k:k + 1]))
            print(f"G4 gas order {order} print-dcell {n}: {len(one) - len(bad)} of {len(one)} parcels' rows are "
                  f"the injection, every {nth} crossing row and the stop of print-dcell 1  "
                  f"{'PASS' if not bad else 'FAIL'}")
            if bad:
                pid, ne, ng, k, a, b = bad[0]
                at = lambda r: " ".join(f"x {q['X']:.6f} y {q['Y']:.6f} image {i}" for i, q in r) or "none"
                print(f"  first: ID {pid}, {ne} rows expected, {ng} written; row {k} expected {at(a)}, written {at(b)}")
            rc |= bool(bad)
    return rc


def main():
    try:
        parts = load(TRAJ)
    except FileNotFoundError:
        print(f"[FAIL] {TRAJ} not found -- did the solver run?")
        return 1
    if not parts:
        print(f"[FAIL] no trajectory rows in {TRAJ}")
        return 1
    print(f"oracle: tau={TAU:.6e} s  L={L:.4e} m  v_inf={V_INF:.4f} m/s  "
          f"drift/height={abs(V_INF)*(LX/U_G - TAU)/LY:.2f} wraps expected\n")

    nviol = 0
    verified = 0
    worst_v = (0.0, "")
    worst_y = (0.0, "")
    total_wraps = {}

    for pid in sorted(parts):
        rows = sorted(parts[pid], key=lambda r: r[0])
        if len(rows) <= 1:
            continue
        xa, ya, _, va, _, _ = rows[0]
        npts = 0
        wraps = 0
        y_prev = ya
        bad = False
        for (x, y, u, v, w, T) in rows:
            if abs(u - U_G) > TOL_U:
                print(f"[FAIL] ID={pid}: u={u:.6f} != u_g -- decoupling broken")
                nviol += 1; bad = True; break
            if abs(w) > TOL_W:
                print(f"[FAIL] ID={pid}: w={w:.2e} != 0")
                nviol += 1; bad = True; break
            if abs(T - T_G) > TOL_T_REL * T_G:
                print(f"[FAIL] ID={pid}: T={T:.3f} != T_g")
                nviol += 1; bad = True; break

            dt = (x - xa) / U_G
            # wrap counter: consecutive-row y jump ~ Ly that is NOT physical motion
            if abs(y - y_prev) > 0.5 * LY:
                wraps += 1
            y_prev = y

            # gate 1: velocity closed form (transport must not touch v)
            v_pred = V_INF + (va - V_INF) * math.exp(-dt / TAU)
            if abs(v - V_INF) > V_BAND:
                tol = HALF_ULP * (2.0 + 2.0 * abs(v - V_INF) / L) + INT_FLOOR
                resid = abs(v - v_pred)
                npts += 1
                if resid / tol > worst_v[0]:
                    worst_v = (resid / tol, f"ID={pid} x={x:.4f}")
                if resid > tol:
                    print(f"[FAIL] ID={pid} x={x:.4f}: |v-v_pred|={resid:.3e} > {tol:.3e}")
                    nviol += 1; bad = True

            # gate 2: position closed form modulo Ly (transport = exact +-Ly)
            y_unwrapped = ya + V_INF * dt + (va - V_INF) * TAU * (1.0 - math.exp(-dt / TAU))
            r = (y - y_unwrapped) % LY
            resid_y = min(r, LY - r)
            if resid_y / TOL_Y > worst_y[0]:
                worst_y = (resid_y / TOL_Y, f"ID={pid} x={x:.4f}")
            if resid_y > TOL_Y:
                print(f"[FAIL] ID={pid} x={x:.4f}: modular y residual "
                      f"{resid_y:.3e} > {TOL_Y:.1e}")
                nviol += 1; bad = True
        total_wraps[pid] = wraps
        if not bad and npts >= MIN_PTS and wraps >= MIN_WRAPS:
            verified += 1

    exits = 0
    try:
        for ln in open(OUTLOC).read().splitlines()[2:]:
            c = ln.split()
            if len(c) == 11 and float(c[0]) > X_EXIT:
                exits += 1
    except FileNotFoundError:
        print(f"[FAIL] {OUTLOC} not found")
        return 1

    wr = sorted(total_wraps.values())
    print(f"particles: {len(parts)}  outlet exits (x>{X_EXIT}): {exits}")
    print(f"wraps per particle: min={wr[0]} max={wr[-1]}  "
          f"(need >= {MIN_WRAPS} each for the gate)")
    print(f"worst v point: resid/tol={worst_v[0]:.3f} ({worst_v[1]})")
    print(f"worst modular-y point: resid/tol={worst_y[0]:.3f} ({worst_y[1]})")
    print(f"verified wrappers: {verified} (need >= {N_GOOD})")

    sp = smoothing_gate()
    zi = zone_images("this run", TRAJ, False)
    ds, code = sibling("ref-ds", DS_SIBLING, False, ("print-dcell",), "[IGLOO-IO]")
    if code != 0:
        print(f"[FAIL] G3 the print-ds run exited {code}")
        zi = 1
    else:
        zi |= zone_images("ref-ds (print-ds 2e-3)", os.path.join(ds, TRAJ), True)
    cg = cadence_gate()
    ok = (nviol == 0 and verified >= N_GOOD and exits == len(parts) and sp == 0 and zi == 0 and cg == 0)
    print(("\n[PASS] 201 periodic transport verified: velocity untouched, "
           "position exact modulo Ly, all particles exit; the source smoothed across the periodic faces; "
           "one trajectory zone per parcel image; print-dcell's cadence counts a wrap as one crossing.") if ok
          else "\n[FAIL] periodic-transport or smoothing violation(s) -- see above.")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

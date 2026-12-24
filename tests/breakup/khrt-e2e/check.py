#!/usr/bin/env python3
"""khrt-e2e gate: KHRT continuous KH-stripping rate vs Reitz-1987 (Tier V/P).

25-drop RADIUS-based Weber sweep (make_pe_case.py --we-convention rad). KHRT (model 3)
has TWO mechanisms: a continuous Kelvin-Helmholtz stripping ODE (npdot integrated, d
relaxes toward dStable) and a Rayleigh-Taylor child/shed EVENT. This case gates the
**KH-stripping rate** — its Tier-V closed form (`r(t)=r_s+(r0-r_s)e^{-t/τ_KH}`) — via
the same initial-rate method as pilch-erdman-e2e: the model-3 rate reduces to
    dd/dt = (dStable - d)/τ_KH,  dStable = 2·B0·λ_KH,  τ_KH = 3.726·B1·r/(λ_KH·Ω_KH)
with the Reitz-87 KH growth-rate Ω_KH and wavelength λ_KH correlations (Reitz 1987
Atomization; Beale-Reitz 1999 hybrid). We code that closed form and require IGLOO's
measured initial dd/dt to match at the injection We.

SCOPE — the gate is the INITIAL rate (first ~3% diameter loss) on RT-FREE drops only,
`We_r >= WE_MIN` (340). Restricting to the leading window keeps this gate measuring KH
stripping and nothing else: a full-trajectory match would blend in the RT shatter.

  The RT-freeness of the window is MEASURED: across all 14 gated drops the largest
  single-interval diameter ratio inside the window is 1.001 (an RT shatter is >= 1.8x),
  i.e. zero RT events intrude; the threshold stands on that measurement. `check_rt.py`
  gates the RT shatter: it fires AND PERSISTS.

Lockstep note: check.py codes the SAME λ_KH/Ω_KH correlation as production, so this
validates the *integration* path (cell crossings, the model-3 npdot→d reduction)
end-to-end — NOT the Reitz-87 correlation itself. That independence gap is closed
unit-side by:
  * `test_kh_rayleigh_limit` — recovers λ_KH/Ω_KH from breakupOde by two-point inversion
    in B0 and checks the We→0, Z→0 corner against Rayleigh's 1878 dispersion relation,
    sharing no constant with the fit;
  * `test_khrt_interaction`  — pins that the ODE and event copies of the KH/RT blocks
    agree on the RT predicate and the tc/told accumulator.

SCATTER — every row of scatter-A.dat carries the diameter of its mass: |m - RHOP pi d^3/6|/m within the E13.6 prints
of m and d, h(m)/m + 3 h(d)/d + 1e-9 (check_scatter_diameter); at least 1000 rows of at least 10 parcels.

ZONES (G3) — one trajectory zone per parcel, its title's parent the injected parcel on the child's (Y, Z) line
(check_zones).
"""
import math
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from trajtime import cumulative_time  # noqa: E402
import datcols  # noqa: E402
import child_ids  # noqa: E402

TRAJ = "OUTPUT/trajectories-A.dat"
OUTLOC = "OUTPUT/outloc-A.dat"
RUN_OUT = "run_out.txt"        # solver stdout: carries the per-pass child counts

# Injected parcel mass-flow for this fixture: 25 inlet cells x 1.23636364e-02 kg/s each,
# measured at injection (initializePart, obj_particles.f90, sets part%mdot before any breakup).
# A parcel's mdot is constant along its trajectory EXCEPT at breakup events, and every
# breakup event is mass-conserving by construction, so the exit total must equal this.
MDOT_INJECTED = 3.0909090909e-01
MDOT_TOL      = 1.0e-4        # E13.6E2 output carries ~6 significant digits

# ---- case inputs (make_pe_case.py --we-convention rad; NOT read from production) ----
RHOG, SIGMA, U_GAS = 1.2, 0.072, 200.0
MUP, RHOP = 1.0e-3, 1000.0
B0, B1, WELIM = 0.61, 20.0, 6.0        # Reitz-87 defaults (Lib_INI case 3)

# ---- gate params ----
WE_MIN  = 340.0      # RT-free initial window above this (measured; see docstring)
TOL_REL = 0.02       # initial-rate tol (observed <0.03% for the gated drops)
N_GOOD  = 12         # of the 14 swept drops with We_r >= 340

# ---- "shed children actually fly" gate ----
N_INJECTED = 25      # inlet cells; IDs 1..25 are injected, higher IDs are KH-shed children
MIN_TRAJ   = 5       # trajectory records a genuinely-integrated parcel must leave: its birth row and four more
MIN_TRAVEL = 1.0e-3  # x-distance it must cover between birth and exit (domain is 0.15 long)
FRAC_FLEW  = 0.90    # fraction of children that must clear both bars (observed 238/241)

# ---- source budget: the gas receives the particle phase's net flux, a shed's included ----
SRC        = "OUTPUT/source.tec"
CP_P       = 4182.0  # INPUT/properties.dat Cp (constant, relative enthalpy: no datum)
TOL_SRC_P  = 5.0e-6  # |sum Fx - (P_in - P_out)| / P_in: the E13.6 bound on outloc mdot (measured 6.1e-7)
TOL_SRC_E  = 5.0e-6  # |sum E - (E_in - E_out)| / E_in: the same bound (measured 6.4e-7)
TOL_SRC_M  = 1.0e-12 # |sum wdot| / mdot_in (model 3 exchanges no mass)
TOL_SRC_T  = 1.0e-12 # |sum Fy|, |sum Fz| / P_in (the flow is along x)

# ---- scatter rows: the diameter of the row's mass at the case's constant density RHOP ----
SCAT = "OUTPUT/scatter-A.dat"
SCAT_SECOND = 1.0e-9     # covers the second-order term 3 (h(d)/d)^2 of the print bound
MIN_SCAT_ROWS, MIN_SCAT_PARCELS = 1000, 10


def kh_rate(d, slip):
    """Reitz-87 KH stripping dd/dt = (dStable-d)/tauKH at (d, slip); 0 if inactive."""
    r = 0.5 * d
    we = r * RHOG * slip**2 / SIGMA
    oh = MUP / math.sqrt(RHOP * SIGMA * r)
    tay = oh * math.sqrt(we)
    omKH = (0.34 + 0.38 * we**1.5) / ((1.0 + oh) * (1.0 + 1.4 * tay**0.6)) \
        * math.sqrt(SIGMA / (RHOP * r**3))
    lamKH = r * 9.02 * (1.0 + 0.45 * math.sqrt(oh)) * (1.0 + 0.4 * tay**0.7) \
        / (1.0 + 0.87 * we**1.67)**0.6
    tauKH = 3.726 * B1 * r / (lamKH * omKH)
    dstab = 2.0 * B0 * lamKH
    if dstab < d and we > WELIM:
        return (dstab - d) / tauKH
    return 0.0


def check_mass_conservation():
    """Total parcel mass-flow out == mass-flow in.

    An event path that re-derives mdot = npdot*rho*d^3*pi/6 from a current d paired with a
    STALE npdot (or a stale d) makes parcel mass jump at every breakup event (29% mass
    CREATED on this case); khrt-stress checks the same balance under heavy shedding. Never
    remove this without replacing it.
    """
    try:
        rows = [l.split() for l in open(OUTLOC)]
    except FileNotFoundError:
        print(f"[FAIL] {OUTLOC} not found")
        return 1
    tot = 0.0
    n = 0
    for c in rows:
        if len(c) in (11, 12) and c[0][0] in "0123456789-":
            try:
                tot += float(c[6]); n += 1
            except ValueError:
                continue
    rel = abs(tot - MDOT_INJECTED) / MDOT_INJECTED
    ok = rel <= MDOT_TOL
    print(f"\nmass conservation: {n} parcels exited, mdot_out={tot:.8e} vs "
          f"mdot_in={MDOT_INJECTED:.8e}, rel={rel:.2e} (tol {MDOT_TOL:.0e}) "
          f"{'PASS' if ok else 'FAIL'}")
    if not ok:
        print("[FAIL] KHRT does not conserve parcel mass-flow (an event's mdot from a stale npdot or d).")
    return 0 if ok else 1


def check_children_integrate():
    """The KH-shed children must actually fly, not be born on the exit plane.

    A child origin captured outside the finalize of the shed step (e.g. in the outer
    cell-crossing loop, guarded only by the LATCHED `addChild`) re-runs on every later
    iteration and walks the child record forward to the parent's current state: the children
    are born ON the exit plane and leave without integrating at all, ZERO trajectory records
    each. Nothing else in the suite can see this — `check_mass_conservation` is blind because
    the shed mass is correct wherever the child is placed, and the KH-rate gate selects
    parents by We_r and never looks at a child.

    Two framings this gate deliberately avoids, both of which look reasonable and are wrong:

      * "child exit x == parent exit x" — every parcel leaves through the same x = 0.15 plane,
        so that equality holds for CORRECT output too. It is not a signature of anything.
      * any parent<->child ID pairing — `kid%ID` follows the drain order over shed lists, not
        the parent index. The apparent "+25" mapping holds only when every parent sheds once.

    It is a POPULATION test, not a per-parcel one, because a parent may legitimately shed in
    its last cells: that child exits before the periodic trajectory print has fired four times
    after its birth row. Observed 238/241 children flying, the three exceptions (IDs 200, 248,
    231, 2 to 4 rows) born in the last three cells. Requiring 100 % would be flaky; requiring
    90 % still separates cleanly from the broken state, where the figure is 0 %.
    """
    try:
        exits = [l.split() for l in open(OUTLOC)]
    except FileNotFoundError:
        print(f"[FAIL] {OUTLOC} not found")
        return 1
    exit_x = {}
    for c in exits:
        if len(c) in (11, 12) and c[0][0] in "0123456789-":
            try:
                exit_x[int(c[8])] = float(c[0])
            except ValueError:
                continue

    born, nrec = {}, {}
    for line in open(TRAJ):
        c = line.split()
        if len(c) in (10, 11) and c[0][0] in "0123456789-":
            try:
                pid, x = int(c[9]), float(c[0])
            except ValueError:
                continue
            nrec[pid] = nrec.get(pid, 0) + 1
            born[pid] = min(born.get(pid, x), x)

    kids = sorted(i for i in exit_x if i > N_INJECTED)
    if not kids:
        print("\n[FAIL] no KH-shed children were created -- this gate would be vacuous; "
              "the shed path is the thing under test.")
        return 1

    grounded = []
    for pid in kids:
        n = nrec.get(pid, 0)
        if n < MIN_TRAJ:
            grounded.append((pid, f"only {n} trajectory record(s)"))
        elif exit_x[pid] - born[pid] < MIN_TRAVEL:
            grounded.append((pid, f"born at x={born[pid]:.6f}, exited at x={exit_x[pid]:.6f}"))

    frac = 1.0 - len(grounded) / len(kids)
    ok = frac >= FRAC_FLEW
    print(f"\nshed children integrate: {len(kids)} children, {len(kids)-len(grounded)} flew "
          f"({frac:.1%}, need >= {FRAC_FLEW:.0%}) {'PASS' if ok else 'FAIL'}")
    for pid, why in grounded[:5]:
        print(f"  [{'note' if ok else 'FAIL'}] child {pid}: {why}")
    if not ok:
        print("[FAIL] shed children reach the exit without integrating (born on the exit plane).")
        return 1
    return 0


def check_multiple_sheds():
    """The per-parent shed list is unbounded — prove at least one parent used it twice.

    A single shed slot per parent (with the pass window advancing) lets a parent shed exactly
    once — a limit of the data structure, not of Reitz-87. The per-parent lists grow, but
    nothing downstream would notice a one-shed cap: mass still balances, children still fly,
    and the KH-rate gate only looks at parents. The only observable is the count itself.

    Pass 1 integrates the N_INJECTED parents and nothing else, so more than N_INJECTED children
    from that pass means some parent shed more than once. Observed 241 from 25 parents.
    """
    counts = []
    try:
        for line in open(RUN_OUT):
            if "number of children" in line:
                counts.append(int(line.split("=")[-1]))
    except FileNotFoundError:
        print(f"\n[FAIL] {RUN_OUT} not found -- cannot confirm that a parent sheds more than once")
        return 1
    if not counts:
        print("\n[FAIL] solver reported no children at all; the shed path did not run")
        return 1
    ok = counts[0] > N_INJECTED
    print(f"\nunbounded shedding: pass-1 children = {counts[0]} from {N_INJECTED} parents "
          f"(need > {N_INJECTED}) {'PASS' if ok else 'FAIL'}; per-pass counts {counts}")
    if not ok:
        print("[FAIL] no parent shed more than once -- a one-shed cap "
              "(single slot per parent, or childDone latched at the capture).")
        return 1
    return 0


def check_zones():
    """G3: the trajectory file holds one zone per parcel, titled `Mat A Group  1 ID <id> parent <pid>` with I= its
    rows, in parcel order (datcols.parcel_zones). The flow is along x, so the 25 injected parcels (IDs 1-25,
    parent 0) ride 25 distinct (Y, Z) lines and a child stays on the line it was born on: its parent is the injected
    parcel on that line, whose x range holds the child's birth row. One zone per child the log counts."""
    try:
        zs = datcols.parcel_zones(TRAJ)
        nlog = sum(int(ln.split("=")[-1]) for ln in open(RUN_OUT) if "number of children" in ln)
    except (OSError, ValueError) as e:
        print(f"\n[FAIL] G3 {e}")
        return 1
    inj = {z["id"]: z for z in zs if z["parent"] == 0}
    lines = {}
    for z in inj.values():
        lines.setdefault((z["rows"][0]["Y"], z["rows"][0]["Z"]), []).append(z["id"])
    kids = [z for z in zs if z["parent"] != 0]
    bad = [z["title"] for z in zs if z["image"] != 0 or (z["parent"] == 0) != (z["id"] <= N_INJECTED)]
    for z in kids:
        b, p = z["rows"][0], inj.get(z["parent"])
        if (p is None or lines.get((b["Y"], b["Z"])) != [z["parent"]]
                or not min(r["X"] for r in p["rows"]) <= b["X"] <= max(r["X"] for r in p["rows"])
                or any((r["Y"], r["Z"]) != (b["Y"], b["Z"]) for r in z["rows"])):
            bad.append(z["title"])
    ok = (not bad and sorted(inj) == list(range(1, N_INJECTED + 1)) and len(lines) == N_INJECTED
          and 0 < len(kids) == nlog)
    print(f"\nG3 one zone per parcel: {len(inj)} injected (parent 0) on {len(lines)} distinct (Y, Z) lines; "
          f"{len(kids)} children ({nlog} in the log), each titled with the injected parcel on its line and born in "
          f"its x range: {len(bad)} off {'PASS' if ok else 'FAIL'}")
    for t in bad[:3]:
        print(f"  [FAIL] {t}")
    return 0 if ok else 1


def check_child_ids():
    """G4: every child's ID is childID(25, its parent's ID, its ordinal on the parent's list) -- rank-local, so a
    parent's children keep their IDs whichever rank integrates the others. Non-vacuous: children of a parent other than
    ID 1 exist (the rule and the census agree on parent 1's alone)."""
    try:
        zs = datcols.parcel_zones(TRAJ)
    except (OSError, ValueError) as e:
        print(f"\n[FAIL] G4 {e}")
        return 1
    bad, n_late = child_ids.check_zones(zs, N_INJECTED)
    ok = not bad and n_late > 0
    print(f"\nG4 child IDs: {n_late} children of parents other than 1, {len(bad)} off the rule "
          f"{'PASS' if ok else 'FAIL'}")
    for b in bad[:3]:
        print(f"  [FAIL] ID {b[0]} parent {b[1]} ordinal {b[2]}: the rule gives {b[3]}")
    return 0 if ok else 1


def load_trajectories(path):
    parts = {}
    for line in open(path):
        c = line.split()
        if len(c) in (10, 11) and c[0][0] in "0123456789-":
            try:
                parts.setdefault(int(c[9]), []).append(
                    (float(c[0]), float(c[3]), float(c[7])))
            except ValueError:
                continue
    return parts


NSUB = 40


def rk4_ref(rows, n):
    """KH-rate reference d(t) over the first n recorded intervals (slip=U-u, RK4)."""
    d = rows[0][2]
    ref = [d]
    for k in range(1, n):
        x0, u0, _ = rows[k - 1]
        x1, u1, _ = rows[k]
        if x1 <= x0:
            ref.append(d); continue
        for j in range(NSUB):
            a0, a1 = j / NSUB, (j + 1) / NSUB
            ua, ub = u0 + a0 * (u1 - u0), u0 + a1 * (u1 - u0)
            sa, sb, sm = U_GAS - ua, U_GAS - ub, U_GAS - 0.5 * (ua + ub)
            dt = (x1 - x0) / NSUB / (0.5 * (ua + ub))
            k1 = kh_rate(d, sa)
            k2 = kh_rate(d + 0.5 * dt * k1, sm)
            k3 = kh_rate(d + 0.5 * dt * k2, sm)
            k4 = kh_rate(d + dt * k3, sb)
            d = d + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
        ref.append(d)
    return ref


def windowed_rates(rows, max_loss=0.03, nmax=6):
    """(slope_meas, slope_ref): same-window LSQ of measured d vs the Reitz KH reference,
    over the leading window with <= max_loss diameter loss (matched averaging cancels the
    finite-window bias of the decelerating rate)."""
    d0 = rows[0][2]
    dm = [d0]
    for k in range(1, min(nmax + 1, len(rows))):
        dm.append(rows[k][2])
        if (d0 - rows[k][2]) / d0 > max_loss:
            break
    t = cumulative_time([r[0] for r in rows[:len(dm)]], [r[1] for r in rows[:len(dm)]])
    n = len(t)
    if n < 2:
        return None, None
    ref = rk4_ref(rows, n)

    def lsq(y):
        sx = sum(t); sy = sum(y)
        sxx = sum(a * a for a in t); sxy = sum(a * b for a, b in zip(t, y))
        return (n * sxy - sx * sy) / (n * sxx - sx * sx)

    return lsq(dm), lsq(ref)


def gate_kh_rate(parts):
    """Initial KH-stripping rate of the RT-free parents; returns (drops gated, violations)."""
    print(f"KHRT KH-stripping gate (initial rate vs Reitz-87, We_r >= {WE_MIN:.0f}):")
    print(f"{'ID':>3} {'We_r':>6} {'rate_IG':>11} {'rate_R87':>11} {'ratio':>6}  verdict")

    n_good = n_viol = 0
    worst = 0.0
    for pid in sorted(parts):
        raw = sorted(parts[pid])          # by x; the dedupe below keeps each x once
        rows = [raw[0]]
        for r in raw[1:]:
            if r[0] > rows[-1][0]:
                rows.append(r)
        if len(rows) < 4:
            continue
        d0, u0 = rows[0][2], rows[0][1]
        slip0 = U_GAS - u0
        wer = 0.5 * d0 * RHOG * slip0**2 / SIGMA
        if wer < WE_MIN:
            continue
        r_ig, r_kh = windowed_rates(rows)
        if r_ig is None or r_kh is None or r_kh >= 0.0:
            continue
        rel = abs(r_ig - r_kh) / abs(r_kh)
        n_good += 1
        worst = max(worst, rel)
        ok = rel <= TOL_REL
        n_viol += 0 if ok else 1
        print(f"{pid:>3} {wer:>6.0f} {r_ig:>11.4e} {r_kh:>11.4e} {r_ig/r_kh:>6.3f}  "
              f"{'PASS' if ok else 'FAIL'}")

    print(f"\ndrops gated (We_r >= {WE_MIN:.0f}): {n_good} (need >= {N_GOOD}); "
          f"violations (rel > {TOL_REL:.0%}): {n_viol}; worst rel {worst:.2e}")
    print("[note] RT shatter is gated separately by check_rt.py; "
          "window measured RT-free.")
    return n_good, n_viol


def read_source(path=SRC):
    """The five cell-centred fields of source.tec (BLOCK packing, three nodal coordinates first)."""
    lines = open(path).read().splitlines()
    zone = next(l for l in lines if l.strip().startswith("ZONE"))
    ni, nj, nk = (int(re.search(r"%s=(\d+)" % c, zone).group(1)) for c in "IJK")
    nnod, ncel = ni * nj * nk, (ni - 1) * (nj - 1) * (nk - 1)
    vals = " ".join(lines[lines.index(zone) + 1:]).split()
    return [[float(v) for v in vals[3 * nnod + f * ncel:3 * nnod + (f + 1) * ncel]]
            for f in range(5)]


def check_source_budget(parts=("mass", "momentum", "energy"), tol_mass=TOL_SRC_M):
    """The gas receives the particle phase's net flux: sum over cells = injected - exiting.

    Each segment deposits (in - out) of mass, momentum and energy flow, so a parcel's deposits
    telescope to (first in - last out). A KH shed moves part of the parent's flux into a child
    born at the shed point: the parent hands the child's birth flux on, it does not deposit it,
    so over the whole field sum(Fx) = P_in - P_out and sum(E) = E_in - E_out with E = mdot(cp T
    + u^2/2). Injected state: the parents' injection rows and MDOT_INJECTED; exit state: the
    outloc records (mdot column 7, |u_p| column 5, T column 4). `parts` selects the budgets a
    case can close ("momentum" and "energy" need the exit flow in outloc column 7); `tol_mass`
    bounds |sum wdot| / mdot_in when the case exchanges no mass.
    """
    try:
        wdot, fx, fy, fz, en = read_source()
    except (FileNotFoundError, StopIteration):
        print(f"\n[FAIL] {SRC} not found or unreadable -- source output off?")
        return 1
    inj = {}
    for line in open(TRAJ):
        c = line.split()
        if len(c) in (10, 11) and c[0][0] in "0123456789-":
            try:
                pid, x = int(c[9]), float(c[0])
                u, v, w, t = (float(c[k]) for k in (3, 4, 5, 6))
            except ValueError:
                continue
            if pid <= N_INJECTED and (pid not in inj or x < inj[pid][0]):
                inj[pid] = (x, u, v, w, t)
    mp = MDOT_INJECTED / N_INJECTED
    p_in = sum(mp * r[1] for r in inj.values())
    e_in = sum(mp * (CP_P * r[4] + 0.5 * (r[1]**2 + r[2]**2 + r[3]**2)) for r in inj.values())
    p_out = e_out = 0.0
    for line in open(OUTLOC):
        c = line.split()
        if len(c) in (11, 12) and c[0][0] in "0123456789-":
            try:
                t, vm, md = float(c[3]), float(c[4]), float(c[6])
            except ValueError:
                continue
            p_out += md * vm
            e_out += md * (CP_P * t + 0.5 * vm * vm)
    fails = 0
    print(f"\nsource budget ({len(inj)} injection rows, P_in {p_in:.6f} N, E_in {e_in:.6e} W):")
    if len(inj) != N_INJECTED:
        print(f"  [FAIL] {len(inj)} injection rows, need {N_INJECTED}")
        fails += 1
    ts = max(abs(sum(fy)), abs(sum(fz))) / p_in
    ok = ts <= TOL_SRC_T
    fails += not ok
    print(f"  transverse |sum Fy|, |sum Fz| = {ts:.1e} of P_in (tol {TOL_SRC_T:.0e}) "
          f"{'PASS' if ok else 'FAIL'}")
    if "mass" in parts:
        rm = abs(sum(wdot)) / MDOT_INJECTED
        ok = rm <= tol_mass
        fails += not ok
        print(f"  mass       sum wdot = {sum(wdot):.6e} kg/s, {rm:.1e} of mdot_in "
              f"(tol {tol_mass:.0e}) {'PASS' if ok else 'FAIL'}")
    if "momentum" in parts:
        rp = abs(sum(fx) - (p_in - p_out)) / p_in
        ok = rp <= TOL_SRC_P
        fails += not ok
        print(f"  momentum   sum Fx = {sum(fx):.6f} N vs P_in - P_out = {p_in - p_out:.6f} N, "
              f"resid {rp:.1e} of P_in (tol {TOL_SRC_P:.0e}) {'PASS' if ok else 'FAIL'}")
    if "energy" in parts:
        re_ = abs(sum(en) - (e_in - e_out)) / e_in
        ok = re_ <= TOL_SRC_E
        fails += not ok
        print(f"  energy     sum E = {sum(en):.6e} W vs E_in - E_out = {e_in - e_out:.6e} W, "
              f"resid {re_:.1e} of E_in (tol {TOL_SRC_E:.0e}) {'PASS' if ok else 'FAIL'}")
    if fails:
        print("[FAIL] the source field does not close the particle-phase budget "
              "(a shed's birth flux deposited in the gas and carried on by the child).")
    return 1 if fails else 0


def half_e13(v):
    """Half a unit of the sixth significant digit of an E13.6 print (0.dddddd E+xx)."""
    return 0.5e-6 * 10.0 ** (math.floor(math.log10(abs(v))) + 1) if v else 0.0


def check_scatter_diameter():
    """Every scatter row's d is the diameter of its m: |m - RHOP pi d^3/6|/m <= h(m)/m + 3 h(d)/d + SCAT_SECOND.

    The bound is the two prints' worst case: a d computed from m in double precision satisfies it on every row. A row
    whose d lags its mass (a per-droplet diameter out of step with the state) does not.
    """
    try:
        zs = datcols.zones(SCAT)
    except (FileNotFoundError, ValueError) as e:
        print(f"[FAIL] scatter diameter: {e}")
        return 1
    n = bad = 0
    worst = worst_rel = 0.0
    ids, off = set(), set()
    for z in zs:
        for r in z["rows"]:
            m, d = r["m<sub>p"], r["d<sub>p"]
            n += 1
            ids.add(r["ID"])
            if m > 0.0 and d > 0.0:
                rel = abs(m - RHOP * math.pi * d ** 3 / 6.0) / m
                ratio = rel / (half_e13(m) / m + 3.0 * half_e13(d) / d + SCAT_SECOND)
            else:
                rel = ratio = float("inf")
            worst = max(worst, ratio)
            if ratio > 1.0:
                bad += 1
                off.add(r["ID"])
                worst_rel = max(worst_rel, rel)
    if n < MIN_SCAT_ROWS or len(ids) < MIN_SCAT_PARCELS:
        print(f"[FAIL] scatter diameter: {n} rows of {len(ids)} parcels, fewer than {MIN_SCAT_ROWS} rows of "
              f"{MIN_SCAT_PARCELS} parcels (vacuous)")
        return 1
    if bad:
        print(f"[FAIL] scatter diameter: {bad} of {n} rows ({len(off)} of {len(ids)} parcels: {sorted(off)[:8]}) "
              f"off m = rho pi d^3/6 beyond the print bound (worst rel {worst_rel:.4e}, {worst:.3e} bounds)")
        return 1
    print(f"  scatter    {n} rows of {len(ids)} parcels: m = rho pi d^3/6 within the E13.6 prints on every row "
          f"(worst {worst:.3f} of the bound) PASS")
    return 0


def main():
    try:
        parts = load_trajectories(TRAJ)
    except FileNotFoundError:
        print(f"[FAIL] {TRAJ} not found -- did the solver run?")
        return 1
    n_good, n_viol = gate_kh_rate(parts)
    rc_mass = check_mass_conservation()
    rc_kids = check_children_integrate()
    rc_shed = check_multiple_sheds()
    rc_src = check_source_budget()
    rc_scat = check_scatter_diameter()
    rc_zone = check_zones()
    rc_ids = check_child_ids()

    if n_good >= N_GOOD and n_viol == 0 and rc_mass == 0 and rc_kids == 0 and rc_shed == 0 \
            and rc_src == 0 and rc_scat == 0 and rc_zone == 0 and rc_ids == 0:
        print("\n[PASS] IGLOO reproduces the Reitz-87 KH-stripping rate at every gated We_r, "
              "conserves parcel mass-flow, sheds children that integrate, writes scatter rows whose "
              "diameter is that of their mass and one trajectory zone per parcel, a child's titled with its parent.")
        return 0
    if n_viol:
        print(f"\n[FAIL] {n_viol} drop(s) deviate from the Reitz-87 KH-stripping rate.")
    return 1


if __name__ == "__main__":
    sys.exit(main())

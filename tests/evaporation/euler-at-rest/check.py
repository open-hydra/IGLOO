#!/usr/bin/env python3
"""euler-at-rest: the Eulerian field of a drop at rest holds its residence, whatever its path.

The count and the mass of a segment are time integrals (npdot Tstay, npdot int m dt): they are deposited for any path.
Its momentum and energy are path means of the parcel's state (int w V |V| dt / int |V| dt, and the same for Z = T),
w the weight of the Euler moments (1 for a material of constant mass, the drop mass for model 2); below a path of
toll = 1e-20 m (variables.f90; a default-real literal, 9.999999682655225e-21) there is no path to weigh by, and they are
the deposited mass times the w-weighted mean of the segment's two end states, (w_s Z_s + w_e Z_e) / (w_s + w_e), the end
state before the jumps applied at the segment's end (a phase change, a breakup event, a coupler's exchange), which the
path moments never see.

One database stream in stuck-cell's box (60 x 5 x 5 cells of 2.5 x 10 x 10 mm, the gas uniform at rest: 600 K, 1.2
kg/m^3, mu 1.8e-5 Pa s, k 0.026 W/m/K, gamma 1.4, R 287 J/kg/K) at (61.5925, 26.37, 36.37) mm, 0.137 of a cell off the
dual faces; out-file ALL, mollify off, Stokes drag and the Stokes heat law (Nu = 2 at every Reynolds number); rho_p 2950
and cp_p 1250 from the property table, Lv 2e5 J/kg; mdot 1e-4 kg/s. A drop at rest in the gas at rest feels no drag
(zero slip), so its path is exactly zero and every segment lasts 20 rest steps of 1e-3 s.

Legs, one run each (G1-o1 is the case's own run):
  G1-o1, G1-o2  an 80 um drop at rest at 300 K, the d2 law with Stefan blowing (LK), at gas orders 1 and 2. Blowing
      scales the Nu = 2 heat by f2 = b / (e^b - 1) with b = -cp_g mdot / (2 pi k_g d) = ln(1 + B_T), which makes it the
      latent sink exactly: T stays T0 and d^2 falls linearly, K = 8 k_g ln(1 + B_T) / (cp_g rho_p),
      B_T = cp_g (T_g - T0) / Lv, t_life = d0^2 / K, m = m0 (1 - t/t_life)^1.5, int m dt = (2/5) m0 t_life.
      G1.1  the exit time within t_life (m_b/m0)^(2/3) + TOL_INT of t_life, m_b = min(1e-6 m0, 1e-20 kg) the burnout
            mass (the burnout fires at the first accepted step at or below it: t_life (1 - (m_b/m0)^(2/3)) <= t_exit)
      G1.2  sum n_p V = npdot t_exit to TOL_SUM + 1e-8 (each segment deposits npdot Tstay; the Tstay add up to
            t_exit, which the exit record prints to 9 digits), and = npdot t_life to the bound of G1.1
      G1.3  sum rho_p V = npdot (2/5) m0 t_life to TOL_INT
      G1.4  T_p = T0 in every cell that holds the field, to TOL_T; u_p = v_p = w_p = 0 exactly (zero slip, zero drag)
      G1.5  the field is not empty, and at gas order 1 it is the parcel's cell alone
  C-<s>  gate of continuity: the G1 drop given the speed s along +x, s = 1e-25, 1e-15, 1e-6 m/s and 0.95 and 1.05 times
      s*, the speed whose first segment's path is toll. Its d^2 law and its temperature do not depend on the speed, so
      every leg holds G1.1 - G1.3. The speed: Stokes drag as the drag law writes it,
      Cd = 24 / (Re + 1e-20) (src/lib/Lib_Drag.f90, drag_Stokes), with d^2 = d0^2 u, u = 1 - t/t_life: in
      sigma = -ln u, d ln v / d sigma = -a Re / (Re + 1e-20), a = t_life / tau0, tau0 = rho_p d0^2 / (18 mu),
      Re = rho_g v d / mu, integrated here by RK4 and the segments' moments by Simpson (4000 intervals a segment). A
      segment whose path int v dt is toll or more deposits the path means: energy T0 npdot Tstay int m v dt / int v dt,
      momentum npdot Tstay int m v^2 dt / int v dt; a segment below toll the two-end means: energy T0 npdot int m dt,
      momentum npdot int m dt (m_s v_s + m_e v_e) / (m_s + m_e). At s <= 1e-8 m/s (the rest speed) the segments are
      those of a drop at rest; above it the drop would slow to rest (restTime) after its life ends: one segment.
      C.1   G1.1 - G1.3 on every leg: the count and the mass do not move with the speed
      C.2   sum T_p rho_p V against the prediction to TOL_E
      C.3   sum u_p rho_p V: 0 at s = 0; against the prediction to TOL_E where no segment has a path (1e-25 m/s,
            0.95 s*: the two-end means) and at 1e-6 m/s; at 1.05 s* and 1e-15 m/s within the bound of continuity,
            0 < P <= npdot m0 s t_exit, its offset from the prediction printed: a segment with a path at a speed below
            the step of the solver's finite-difference Jacobian, sqrt(1.1e-16 max(1e-5, |v|)) = 3.3e-11 m/s (OSLO's
            SDIRK4), integrates the momentum moment m v |v| inexactly (its secant over that step is not its
            derivative; the path's |v| and the energy's m T |v| are linear in v, their secant exact), at an amount far
            under the solver's absolute tolerance: with a step relative to |v| the offset falls to 9.2e-10 and 1.7e-9
      C.4   the energy's step between 0.95 s* (no segment with a path) and 1.05 s* (the first one with a path): the
            first segment's path mean less its time mean, T0 npdot (Tstay int m v dt / int v dt - int m dt) over it,
            to TOL_E of the energy, positive and not past that prediction by more than TOL_E of the energy
      The legs with a path (1.05 s*, 1e-15 and 1e-6 m/s) pin the present definition of a moving segment's deposit
      (path means times the residence), not a physical value: at 1e-6 m/s it puts T_p at 482 K for a drop that is at
      300 K all its life.
  H1-o1, H1-o2  model 1: the 80 um drop without evaporation heats at rest, T = T_g - (T_g - T0) e^(-t/tau_T),
      tau_T = rho_p cp_p d0^2 / (12 k_g), until the stuck-cell stop (11 segments of 0.02 s)
      H1.1  sum rho_p V = mdot t_exit to TOL_SUM + the exit time's digits
      H1.2  sum T_p rho_p V = mdot sum_k h_k (T_k + T_k+1) / 2 over the rows (one per segment end; T to 5e-7 K)
      H1.3  ... = mdot int T dt (closed form) to the trapezoid's error term, sum_k h_k^3 / 12 max |T''|,
            |T''| = (T_g - T0) / tau_T^2 e^(-t/tau_T) at the segment's start, + H1.2's digits; the end state alone
            (sum_k h_k T_k+1) is further than three bounds from it
  H2-o1, H2-o2  model 2 without blowing: a 20 um drop heats while it evaporates and burns out inside its first segment
      H2.1  one segment (t_exit < 0.02 s, no row between the first and the last), a burnout (bc 0, T_exit - T0 > 50 K)
      H2.2  T_p = (m0 T0 + m_e T_e) / (m0 + m_e) in every cell that holds the field, m_e the exit mass (at most m_b),
            to 1e-9 K + (m_e/m0) (T_e - T0): the start state, where the mass was; the unweighted mean is
            (T_e - T0) / 2 off, the end state T_e - T0
  N1  model 6: a 40 um drop at rest nucleates at T-nuc = 0.8 T-melt inside its first segment (T-melt 2327 K, h-fus 3e7
      J/kg so that the plateau outlasts the run), jumps to T-melt and stays there to the stuck-cell stop. Its start
      temperature T0 = 2 T-melt - T-nuc makes the first segment's two-end mean, with the end before the jump, T-melt:
      N1.1  the exit at T-melt, t_exit - t_n a whole number of segments within the crossing's interpolation in time,
            dt^2 / (8 tau) with dt the rest step, t_n = tau ln((T0 - T_g)/(T-nuc - T_g)), tau = rho_p cp_p d^2/(12 k_g);
            the plateau, (1 - f0) rho_p d^2 h-fus / (12 k_g (T-melt - T_g)) from t_n, ends after the exit
      N1.2  T_p = T-melt to 1e-9 and sum rho_p V = mdot t_exit; the end after the jump gives T-melt + (T-melt -
            T-nuc) t_n / (2 t_exit)
      N1.3  sum T_p rho_p V = mdot int T dt (closed form) within the trapezoid's t_n^3/12 max|T''| on the first segment
            plus (T-melt - T-nuc) times the crossing time's bound; the end after the jump more than three bounds off
  W8-o1, W8-o2  model 8: a 20 um aluminium drop at rest burns (burn-box-cap's material line and table: the Beckstead law,
      share 0.2, its oxide carried) from T0 = T_g = 600 K to burnout inside its first segment; W8F the same drop failed
      by [IGLOO-Numerics] fail-after, its segment reverted to the last accepted state:
      W8.1  one segment, a burnout (W8) or the failure (W8F), sum n_p V = npdot t_exit to TOL_SUM + 1e-8, the drop
            holding its oxide (m_e > 0.1 m0) and heated so that the metal's weight alone (T0) and no weights ((T0 +
            T_e)/2) lie more than 100 of W8.2's tolerances off
      W8.2  T_p = (m0 T0 + m_e T_e) / (m0 + m_e), m_e = m_Al + m_ox and T_e of the last row, to 2e-6 (T_e - T0) + 2e-6 K
            (the rows' digits): the weight of model 8 is the drop's whole mass; by the metal alone (m_Al,e <= m_b) T_p
            would be T0

Tolerances: TOL_SUM 1e-12, the rounding of a sum of 5 to 11 deposits and of the field's 16 digits; TOL_INT 1e-8, the
solver's 1e-11 per step over at most 1e3 accepted steps; TOL_T 1e-9 K, the rounding of the blowing balance
(Q f2 + mdot Lv, 1e-16 of Q) over the life; TOL_E 1e-8, TOL_INT's argument for the energy and the momentum (the oracle's
quadrature is good to 1e-11).
"""
import math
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
INI = open(os.path.join(HERE, "input.ini")).read()
GAS = dict(mbc.GAS_VARS)
TG, MU, KG, GAM, RG, RHOG = GAS["T"], GAS["MIL"], GAS["KL"], GAS["GAM"], GAS["R"], GAS["Roi( 1 )"]
CPG = GAM * RG / (GAM - 1.0)
_prop = open(os.path.join(HERE, "..", "..", "common", "properties.dat")).read().split("\n")[4].split()
CP_P, RHO_P = float(_prop[1]), float(_prop[2])


def key(name, text=INI):
    return float(re.search(r"(?m)^%s\s*=\s*(\S+)" % re.escape(name), text).group(1))


D0, MDOT, T0, LV = key("diam"), key("mdot"), key("temp0"), key("latent-heat")
TOLL = 9.999999682655225e-21          # variables.f90 toll = 1e-20, a default-real literal
V_REST, DT_REST, SEG = 1e-8, 1e-3, 20  # the rest speed, the rest step, steps per segment
V_JAC = math.sqrt(1.1e-16 * 1e-5)      # the step of SDIRK4's finite-difference Jacobian for |y| < 1e-5 (OSLO)
EPS_BURN, M_BURN_ABS = 1e-6, 1e-20
TM, TN, D_N = 2327.0, 0.8 * 2327.0, 40e-6   # the nucleation leg: T-melt, T-nuc (the default, 0.8 T-melt), diameter
HFUS_N, T0_N = 3e7, 2.0 * 2327.0 - 0.8 * 2327.0   # h-fus, the start temperature whose mean with T-nuc is T-melt
PHASE_N = "condensed-dispersed phase\nA 1 T-melt=2327 h-fus=3e7 cp-solid=600\n"
CAP = os.path.normpath(os.path.join(HERE, "..", "..", "combustion", "burn-box-cap", "INPUT"))
D_B, T0_B, FAIL_B = 20e-6, 600.0, 0.005     # the burning leg: diameter, start temperature, fail-after [s]
TOL_SUM, TOL_INT, TOL_T, TOL_E = 1e-12, 1e-8, 1e-9, 1e-8
fails = []


def fail(msg):
    fails.append(msg)


def mass(d):
    return RHO_P * math.pi / 6.0 * d ** 3


def d2law(d0):
    """m0, npdot, t_life, the burnout mass, a = t_life / tau0 of the blowing d2 law at T0"""
    bt = CPG * (TG - T0) / LV
    k = 8.0 * KG * math.log(1.0 + bt) / (CPG * RHO_P)
    m0 = mass(d0)
    tl = d0 ** 2 / k
    return m0, MDOT / m0, tl, min(EPS_BURN * m0, M_BURN_ABS), tl / (RHO_P * d0 ** 2 / (18.0 * MU))


# ---------------------------------------------------------------------------------------------------- the runs
def run_leg(tag, ini, files=None):
    """one run in OUTPUT/legs/<tag>; files: INPUT files of its own, by name: a text, or a path to link"""
    d = os.path.join(HERE, "OUTPUT", "legs", tag)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, "OUTPUT"))
    if files:
        os.makedirs(os.path.join(d, "INPUT"))
        for f in ("solfile.tec", "bc.txt", "phase.txt", "properties.dat"):
            v = files.get(f, os.path.join(HERE, "INPUT", f))
            if os.path.isabs(v):
                os.symlink(v, os.path.join(d, "INPUT", f))
            else:
                open(os.path.join(d, "INPUT", f), "w").write(v)
    else:
        os.symlink(os.path.join(HERE, "INPUT"), os.path.join(d, "INPUT"))
    open(os.path.join(d, "input.ini"), "w").write(ini)
    with open(os.path.join(d, "run_out.txt"), "w") as o, open(os.path.join(d, "run_err.txt"), "w") as e:
        rc = subprocess.run([IGLOO], cwd=d, stdout=o, stderr=e).returncode
    if rc != 0:
        fail("%s: the run exited %d" % (tag, rc))
        return None
    return d


def sub(text, pattern, repl):
    out, n = re.subn(pattern, repl, text, flags=re.M)
    assert n == 1, (pattern, n)
    return out


def order(ini, o):
    return sub(ini, r"^gas-order\s*=.*$", "gas-order    = %d" % o)


def speed(ini, s):
    return sub(ini, r"^up\s*=.*$", "up    = %.17g" % s)


def heating(ini):
    """model 1: no evaporation (the evaporation keys and section dropped)"""
    ini = sub(ini, r"^evaporation\s*=.*\n", "")
    ini = sub(ini, r"^evaporation-blowing\s*=.*\n", "")
    return sub(ini, r"^\[IGLOO-Evaporation\]\n(?:[^\[\n].*\n)*", "")


def nucleation(ini):
    """model 6: the heating deck freezing, the drop of N1"""
    ini = sub(heating(ini), r"^\[IGLOO-Physics\]\n", "[IGLOO-Physics]\nsolidification = on\n")
    ini = sub(ini, r"^diam\s*=.*$", "diam  = %.17g" % D_N)
    return sub(ini, r"^temp0\s*=.*$", "temp0 = %.17g" % T0_N)


def burning(ini, fail_after=None):
    """model 8: the heating deck burning with burn-box-cap's material (its oxide carried), the drop of W8"""
    ini = sub(heating(ini), r"^\[IGLOO-Phase\]\n(?:[^\[\n].*\n)*", "")
    ini = sub(ini, r"^\[IGLOO-Physics\]\n",
              "[IGLOO-Physics]\ncombustion = Beckstead none\ncarry = constant none\n")
    if fail_after:
        ini = sub(ini, r"^\[IGLOO-Numerics\]\n", "[IGLOO-Numerics]\nfail-after = %.17g\n" % fail_after)
    ini = sub(ini, r"^diam\s*=.*$", "diam  = %.17g" % D_B)
    return sub(ini, r"^temp0\s*=.*$", "temp0 = %.17g" % T0_B)


def no_blowing(ini, d):
    ini = sub(ini, r"^evaporation-blowing\s*=.*$", "evaporation-blowing = none")
    return sub(ini, r"^diam\s*=.*$", "diam  = %.17g" % d)


# ---------------------------------------------------------------------------------------------------- reading
def field(d):
    """the cells of euler1.tec: (volume, rho_p, u_p, v_p, w_p, T_p, n_p), and the volume of each"""
    lines = open(os.path.join(d, "OUTPUT", "euler1.tec")).read().splitlines()
    zl = next(n for n, l in enumerate(lines) if l.strip().upper().startswith("ZONE"))
    zone = " ".join(lines[zl:zl + 2])
    I, J, K = (int(re.search(r"\b%s\s*=\s*(\d+)" % a, zone).group(1)) for a in "IJK")
    nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
    vals = []
    for l in lines[zl + 1:]:
        t = l.strip()
        if not t or t.startswith(",") or t.upper().startswith(("DATAPACKING", "VARLOCATION")):
            continue
        vals.extend(float(v) for v in t.split())
    assert len(vals) == 3 * nn + 6 * nc, (len(vals), nn, nc)
    x, y, z = (vals[a * nn:(a + 1) * nn] for a in range(3))
    def node(c, i, j, k):
        return c[i + I * (j + J * k)]
    cells = []
    for k in range(K - 1):
        for j in range(J - 1):
            for i in range(I - 1):
                vol = ((node(x, i + 1, j, k) - node(x, i, j, k)) * (node(y, i, j + 1, k) - node(y, i, j, k))
                       * (node(z, i, j, k + 1) - node(z, i, j, k)))
                c = i + (I - 1) * (j + (J - 1) * k)
                cells.append((vol,) + tuple(vals[3 * nn + a * nc + c] for a in range(6)))
    return cells


def totals(cells):
    """sum n_p V, rho_p V, T_p rho_p V, u_p rho_p V, |v_p|+|w_p| rho_p V, the cells holding the field"""
    held = [c for c in cells if c[1] != 0.0]
    return (sum(c[0] * c[6] for c in cells), sum(c[0] * c[1] for c in cells), sum(c[0] * c[1] * c[5] for c in cells),
            sum(c[0] * c[1] * c[2] for c in cells), sum(c[0] * c[1] * (abs(c[3]) + abs(c[4])) for c in cells), held)


def exit_rec(d):
    r = datcols.rows(os.path.join(d, "OUTPUT", "outloc-A.dat"))
    assert len(r) == 1, len(r)
    return r[0]


def traj(d, mass_=False):
    r = datcols.rows(os.path.join(d, "OUTPUT", "trajectories-A.dat"))
    if mass_:
        return [(x["time"], x["T"], x["m<sub>p"]) for x in r]
    return [(x["time"], x["T"]) for x in r]


# ---------------------------------------------------------------------------------------------------- the gates
def gate1(tag, d, s=0.0):
    """G1.1 - G1.5 on a leg of the blowing drop; returns its totals and exit time"""
    m0, npdot, tl, mb, a = d2law(D0)
    e = exit_rec(d)
    te = e["time"]
    nv, mv, ev, pv, pt, held = totals(field(d))
    bnd = (mb / m0) ** (2.0 / 3.0) + TOL_INT
    if not abs(te - tl) <= bnd * tl:
        fail("G1.1 %s: exit time %.9e s, t_life %.9e s: %.2e of it, bound %.2e" % (tag, te, tl, abs(te / tl - 1), bnd))
    if not abs(nv - npdot * te) <= TOL_SUM * npdot * te + 1e-8 * npdot * te:
        fail("G1.2 %s: sum n_p V %.12e, npdot t_exit %.12e" % (tag, nv, npdot * te))
    if not abs(nv / (npdot * tl) - 1.0) <= bnd:
        fail("G1.2 %s: sum n_p V %.9e against npdot t_life %.9e: %.2e, bound %.2e"
             % (tag, nv, npdot * tl, abs(nv / (npdot * tl) - 1.0), bnd))
    mref = npdot * 0.4 * m0 * tl * (1.0 - max(0.0, 1.0 - te / tl) ** 2.5)
    if not abs(mv / mref - 1.0) <= TOL_INT:
        fail("G1.3 %s: sum rho_p V %.12e against npdot (2/5) m0 t_life %.12e: %.2e, tolerance %.0e"
             % (tag, mv, mref, abs(mv / mref - 1.0), TOL_INT))
    if not held:
        fail("G1.5 %s: no cell holds the field (sum n_p V %.3e, sum rho_p V %.3e)" % (tag, nv, mv))
    print("  %-10s t_exit %.9e s (t_life %.9e), sum n_p V / npdot t_life - 1 = %.2e, sum rho_p V / closed form - 1 "
          "= %.2e, %d cells" % (tag, te, tl, nv / (npdot * tl) - 1.0, mv / mref - 1.0 if mref else 0.0, len(held)))
    return nv, mv, ev, pv, pt, held, te


def gate1_rest(tag, d, order_):
    nv, mv, ev, pv, pt, held, te = gate1(tag, d)
    worst = max((abs(c[5] - T0) for c in held), default=0.0)
    if held and not worst <= TOL_T:
        fail("G1.4 %s: T_p off T0 = %.1f K by up to %.3e K" % (tag, T0, worst))
    if any(c[2] != 0.0 or c[3] != 0.0 or c[4] != 0.0 for c in held):
        fail("G1.4 %s: a velocity of the field is not zero (sum u_p rho_p V %.3e)" % (tag, pv))
    if order_ == 1 and len(held) != 1:
        fail("G1.5 %s: %d cells hold the field at gas order 1, the parcel's alone expected" % (tag, len(held)))
    print("  %-10s T_p - T0 up to %.2e K, u_p, v_p, w_p zero in %d cells" % (tag, worst, len(held)))


def segments(s, te):
    """the segment ends of the C leg at speed s that ends at t_exit"""
    if s > V_REST:
        return [0.0, te]
    b = [0.0]
    while b[-1] + SEG * DT_REST < te * (1.0 - 1e-9):
        b.append(b[-1] + SEG * DT_REST)
    return b + [te]


def predict(s, te, n=4000):
    """the C leg's energy and momentum, segment by segment, and which segments have a path: the speed integrated in
    sigma = -ln(1 - t/t_life) by RK4 under the drag law's Stokes Cd, the moments by Simpson (n intervals a segment)"""
    m0, npdot, tl, mb, a = d2law(D0)
    c = RHOG * D0 / MU

    def rate(lv, sg):                                        # d ln v / d sigma
        re_ = c * math.exp(lv - 0.5 * sg)
        return -a * re_ / (re_ + 1e-20)

    e = p = 0.0
    segs, lv = [], math.log(s) if s > 0 else None
    for t1, t2 in zip(segments(s, te)[:-1], segments(s, te)[1:]):
        g1, g2 = -math.log(1.0 - t1 / tl), -math.log(max(1.0 - t2 / tl, 1e-300))
        h = (g2 - g1) / n
        mm = mv = mv2 = lk = 0.0
        vs = math.exp(lv) if s > 0 else 0.0
        for k in range(n + 1):
            sg = g1 + k * h
            v = math.exp(lv) if s > 0 else 0.0
            w = (1 if k in (0, n) else (4 if k % 2 else 2)) * h / 3.0 * tl * math.exp(-sg)   # Simpson weight of dt
            m = m0 * math.exp(-1.5 * sg)
            mm += w * m; lk += w * v; mv += w * m * v; mv2 += w * m * v * v
            if s > 0 and k < n:                                # RK4 step to the next node
                k1 = rate(lv, sg); k2 = rate(lv + 0.5 * h * k1, sg + 0.5 * h)
                k3 = rate(lv + 0.5 * h * k2, sg + 0.5 * h); k4 = rate(lv + h * k3, sg + h)
                lv += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
        ve = math.exp(lv) if s > 0 else 0.0
        ms, me = m0 * math.exp(-1.5 * g1), m0 * math.exp(-1.5 * g2)
        if lk >= TOLL:
            e += T0 * npdot * (t2 - t1) * mv / lk
            p += npdot * (t2 - t1) * mv2 / lk
        else:
            e += T0 * npdot * mm
            p += npdot * mm * (ms * vs + me * ve) / (ms + me)
        segs.append((lk >= TOLL, lk, T0 * npdot * ((t2 - t1) * mv / lk - mm) if lk > 0 else 0.0))
    return e, p, segs


def ratio(x, y):
    return x / y - 1.0 if y else float("inf")


def gate3(legs):
    print("  continuity (gas order 1): s [m/s], segments with a path / all, E / (T0 sum rho_p V), P / (s sum rho_p V)")
    res = {}
    for s, tag, d in legs:
        nv, mv, ev, pv, pt, held, te = gate1(tag, d, s)
        ep, pp, segs = predict(s, te)
        res[s] = (ev, segs)
        m0, npdot, tl, mb, a = d2law(D0)
        if s == 0.0:
            if pv != 0.0 or pt != 0.0:
                fail("C.3 %s: momentum %.3e at rest" % (tag, pv))
        elif any(x[0] for x in segs) and s < V_JAC:
            if not 0.0 < pv <= npdot * m0 * s * te:
                fail("C.3 %s: sum u_p rho_p V %.6e outside (0, npdot m0 s t_exit = %.6e]" % (tag, pv, npdot * m0 * s * te))
        elif not abs(ratio(pv, pp)) <= TOL_E:
            fail("C.3 %s: sum u_p rho_p V %.12e, prediction %.12e (%.2e)" % (tag, pv, pp, ratio(pv, pp)))
        if not abs(ratio(ev, ep)) <= TOL_E:
            fail("C.2 %s: sum T_p rho_p V %.12e, prediction %.12e (%.2e)" % (tag, ev, ep, ratio(ev, ep)))
        if pt != 0.0:
            fail("C.3 %s: a transverse momentum %.3e" % (tag, pt))
        print("  %-10s %.6e  %d/%d  E/(T0 M) %.12f (prediction %.12f)  P/(sM) %s (prediction %s)"
              % (tag, s, sum(x[0] for x in segs), len(segs), ev / (T0 * mv) if mv else 0.0, ep / (T0 * mv) if mv else 0.0,
                 "%.12f" % (pv / (s * mv)) if s and mv else "0", "%.12f" % (pp / (s * mv)) if s and mv else "0"))
    return res


def threshold(lo, hi):
    """C.4: the energy's step across toll at the first segment"""
    if not (hi[1][0][0] and not any(x[0] for x in hi[1][1:]) and not any(x[0] for x in lo[1])):
        fail("C.4: the threshold legs do not straddle toll at the first segment alone: paths %s, %s"
             % (["%.3e" % x[1] for x in lo[1]], ["%.3e" % x[1] for x in hi[1]]))
        return
    step = hi[1][0][2]
    got = hi[0] - lo[0]
    if not (abs(got - step) <= TOL_E * hi[0] and 0.0 < got <= step + TOL_E * hi[0]):
        fail("C.4: the energy steps by %.9e across toll, the first segment's path mean less its time mean %.9e"
             % (got, step))
    print("  C.4 the step across toll (paths %.4e / %.4e m against toll %.4e): %.9e, %.3e of the energy; the first "
          "segment's path mean less its time mean %.9e" % (lo[1][0][1], hi[1][0][1], TOLL, got, got / hi[0], step))


def heat1(tag, d):
    """H1: model 1 heating at rest"""
    tau = RHO_P * CP_P * D0 ** 2 / (12.0 * KG)
    e = exit_rec(d)
    te = e["time"]
    nv, mv, ev, pv, pt, held = totals(field(d))
    rows = traj(d)
    b = sorted(set([0.0] + [t for t, _ in rows] + [te]))
    tk = {t: T for t, T in rows}
    tk.setdefault(0.0, T0)
    if not abs(mv - MDOT * te) <= (TOL_SUM + 5e-9) * MDOT * te:
        fail("H1.1 %s: sum rho_p V %.12e, mdot t_exit %.12e" % (tag, mv, MDOT * te))
    pin = MDOT * sum((t2 - t1) * 0.5 * (tk[t1] + tk[t2]) for t1, t2 in zip(b[:-1], b[1:]))
    pin_tol = MDOT * te * (5e-7 + 1e-8 * TG)
    if not abs(ev - pin) <= pin_tol:
        fail("H1.2 %s: sum T_p rho_p V %.12e, the two-end rule over the rows %.12e (%.2e, tolerance %.2e)"
             % (tag, ev, pin, ev - pin, pin_tol))
    truth = MDOT * (TG * te - (TG - T0) * tau * (1.0 - math.exp(-te / tau)))
    bound = MDOT * sum((t2 - t1) ** 3 / 12.0 * (TG - T0) / tau ** 2 * math.exp(-t1 / tau)
                       for t1, t2 in zip(b[:-1], b[1:])) + pin_tol
    endst = MDOT * sum((t2 - t1) * tk[t2] for t1, t2 in zip(b[:-1], b[1:]))
    if not abs(ev - truth) <= bound:
        fail("H1.3 %s: sum T_p rho_p V %.9e, mdot int T dt %.9e (%.3e), the trapezoid's bound %.3e"
             % (tag, ev, truth, ev - truth, bound))
    if not abs(endst - truth) > 3.0 * bound:
        fail("H1.3 %s: the end state alone is %.3e from the time integral, within three bounds (%.3e): vacuous"
             % (tag, endst - truth, bound))
    if len(b) < 6:
        fail("H1 %s: %d segment ends" % (tag, len(b)))
    print("  %-10s %d segments to %.6f s: E %.9e, the rule %.9e (%.1e), mdot int T dt %.9e (%.2e, bound %.2e); the "
          "end state alone %.2e off" % (tag, len(b) - 1, te, ev, pin, ev - pin, truth, ev - truth, bound, endst - truth))


def heat2(tag, d):
    """H2: model 2 without blowing, one segment to burnout"""
    m0 = mass(key("diam", open(os.path.join(d, "input.ini")).read()))
    e = exit_rec(d)
    te, Te, de = e["time"], e["T"], e["d<sub>p</sub>"]
    me = mass(de)
    rows = traj(d)
    nv, mv, ev, pv, pt, held = totals(field(d))
    if not (te < SEG * DT_REST and len(rows) == 2 and e["bc"] == 0):
        fail("H2.1 %s: t_exit %.6e s, %d rows, bc %d: one segment ending in a burnout expected" % (tag, te, len(rows),
                                                                                               e["bc"]))
    if not Te - T0 > 50.0:
        fail("H2.1 %s: the drop heats by %.3f K only: the end-state and unweighted means would not differ" % (tag, Te - T0))
    if not held:
        fail("H2.2 %s: no cell holds the field" % tag)
    want = (m0 * T0 + me * Te) / (m0 + me)
    worst = max((abs(c[5] - want) for c in held), default=0.0)
    if not worst <= 1e-9 + (me / m0) * (Te - T0):
        fail("H2.2 %s: T_p %.9f K, the mass-weighted two-end mean %.9f K (T0 %.1f, T_exit %.6f): off by %.3e K"
             % (tag, held[0][5] if held else float("nan"), want, T0, Te, worst))
    print("  %-10s t_exit %.6e s, T_exit %.6f K, m_exit/m0 %.2e: T_p - T0 up to %.2e K in %d cells (unweighted mean "
          "%.3f K, end state %.3f K)" % (tag, te, Te, me / m0, max((abs(c[5] - T0) for c in held), default=0.0),
                                         len(held), 0.5 * (T0 + Te), Te))


def nucl(tag, d):
    """N1: model 6 nucleating at rest"""
    tau = RHO_P * CP_P * D_N ** 2 / (12.0 * KG)
    tn = tau * math.log((T0_N - TG) / (TN - TG))
    dtn = DT_REST ** 2 / (8.0 * tau) + 1e-9
    f0 = CP_P * (TM - TN) / HFUS_N
    tend = tn + (1.0 - f0) * RHO_P * D_N ** 2 * HFUS_N / (12.0 * KG * (TM - TG))
    e = exit_rec(d)
    te, Te = e["time"], e["T"]
    nv, mv, ev, pv, pt, held = totals(field(d))
    k = round((te - tn) / (SEG * DT_REST))
    if not (abs(Te - TM) <= 1e-6 and k >= 3 and abs(te - tn - k * SEG * DT_REST) <= dtn and tend > te):
        fail("N1.1 %s: exit at %.9e s, T %.6f K; t_n %.9e s, %d segments after it (off by %.2e s, bound %.2e), the "
             "plateau ends at %.6e s" % (tag, te, Te, tn, k, te - tn - k * SEG * DT_REST, dtn, tend))
    if not abs(mv - MDOT * te) <= (TOL_SUM + 5e-9) * MDOT * te:
        fail("N1.2 %s: sum rho_p V %.12e, mdot t_exit %.12e" % (tag, mv, MDOT * te))
    worst = max((abs(c[5] - TM) for c in held), default=float("inf"))
    if not worst <= 1e-9 * TM:
        fail("N1.2 %s: T_p off T-melt %.1f K by up to %.6e K (the end after the jump: %.6e K)"
             % (tag, TM, worst, 0.5 * (TM - TN) * tn / te))
    truth = MDOT * (TG * tn + (T0_N - TG) * tau * (1.0 - math.exp(-tn / tau)) + (te - tn) * TM)
    bound = MDOT * (tn ** 3 / 12.0 * (T0_N - TG) / tau ** 2 + (TM - TN) * dtn)
    post = ev + MDOT * tn * 0.5 * (TM - TN)
    if not abs(ev - truth) <= bound:
        fail("N1.3 %s: sum T_p rho_p V %.9e, mdot int T dt %.9e (%.3e), bound %.3e" % (tag, ev, truth, ev - truth, bound))
    if not abs(post - truth) > 3.0 * bound:
        fail("N1.3 %s: the end after the jump is %.3e from the time integral, within three bounds (%.3e): vacuous"
             % (tag, post - truth, bound))
    print("  %-10s t_n %.6e s, exit %.6e s (%d segments after t_n), T_exit %.6f K: T_p - T-melt %.2e K; E - mdot int T "
          "dt %.3e (bound %.3e), the end after the jump %.3e" % (tag, tn, te, k, Te, worst, ev - truth, bound,
                                                                post - truth))


def burn8(tag, d, failed=False):
    """W8: model 8 burning at rest, one segment"""
    m0 = mass(D_B)
    npdot = MDOT / m0
    e = exit_rec(d)
    te = e["time"]
    rows = traj(d, True)
    nv, mv, ev, pv, pt, held = totals(field(d))
    te_, Te, me = rows[-1] if rows else (0.0, 0.0, 0.0)
    log = open(os.path.join(d, "run_out.txt")).read()
    ended = ("Run_ODESolver err=" in log) if failed else (e["bc"] == 0)
    if not (te < SEG * DT_REST and len(rows) == 2 and ended):
        fail("W8.1 %s: t_exit %.6e s, %d rows, bc %d, solver failure %s: one segment ending in a %s expected"
             % (tag, te, len(rows), e["bc"], "Run_ODESolver err=" in log, "failure" if failed else "burnout"))
    if not abs(nv - npdot * te) <= (TOL_SUM + 1e-8) * npdot * te:
        fail("W8.1 %s: sum n_p V %.12e, npdot t_exit %.12e" % (tag, nv, npdot * te))
    want = (m0 * T0_B + me * Te) / (m0 + me)
    tol = 2e-6 * abs(Te - T0_B) + 2e-6
    if not (min(abs(want - T0_B), abs(want - 0.5 * (T0_B + Te))) > 100.0 * tol and me > 0.1 * m0):
        fail("W8.1 %s: T_e - T0 %.3f K, m_e/m0 %.3e: the metal's weight alone or no weights within 100 tolerances"
             % (tag, Te - T0_B, me / m0))
    if not me * te <= mv / npdot <= m0 * te:
        fail("W8.1 %s: sum rho_p V / npdot %.6e outside [m_e t_exit, m0 t_exit] = [%.6e, %.6e]"
             % (tag, mv / npdot, me * te, m0 * te))
    worst = max((abs(c[5] - want) for c in held), default=float("inf"))
    if not worst <= tol:
        fail("W8.2 %s: T_p %.6f K, the mass-weighted two-end mean %.6f K (T0 %.1f, T_e %.6f, m_e/m0 %.6e): off by %.3e"
             % (tag, held[0][5] if held else float("nan"), want, T0_B, Te, me / m0, worst))
    print("  %-10s t_exit %.6e s, T_e %.6f K, m_e/m0 %.6f: T_p %.6f K against %.6f K (%.1e; the metal's weight alone "
          "%.3f K, no weights %.3f K)" % (tag, te, Te, me / m0, held[0][5] if held else float("nan"), want, worst, T0_B,
                                           0.5 * (T0_B + Te)))


# ---------------------------------------------------------------------------------------------------- main
m0_, npdot_, tl_, mb_, a_ = d2law(D0)
p1 = tl_ / (a_ + 1.0) * (1.0 - (1.0 - SEG * DT_REST / tl_) ** (a_ + 1.0))   # int_0^0.02 s (1 - t/t_life)^a dt
s_star = TOLL / p1
print("euler-at-rest: m0 %.6e kg, npdot %.6e 1/s, t_life %.9e s, a %.6f, s* %.6e m/s" % (m0_, npdot_, tl_, a_, s_star))
gate1_rest("G1-o1", HERE, 1)
d = run_leg("G1-o2", order(INI, 2))
if d:
    gate1_rest("G1-o2", d, 2)

legs = [(0.0, "C-0", HERE)]
for s, tag in ((1e-25, "C-1e-25"), (0.95 * s_star, "C-0.95s*"), (1.05 * s_star, "C-1.05s*"), (1e-15, "C-1e-15"),
               (1e-6, "C-1e-6")):
    d = run_leg(tag, speed(INI, s))
    if d:
        legs.append((s, tag, d))
res = gate3(legs)
if 0.95 * s_star in res and 1.05 * s_star in res:
    threshold(res[0.95 * s_star], res[1.05 * s_star])

for o in (1, 2):
    d = run_leg("H1-o%d" % o, order(heating(INI), o))
    if d:
        heat1("H1-o%d" % o, d)
for o in (1, 2):
    d = run_leg("H2-o%d" % o, order(no_blowing(INI, 20e-6), o))
    if d:
        heat2("H2-o%d" % o, d)

d = run_leg("N1", nucleation(INI), {"phase.txt": PHASE_N})
if d:
    nucl("N1", d)
for o in (1, 2):
    d = run_leg("W8-o%d" % o, order(burning(INI), o), {"phase.txt": os.path.join(CAP, "phase.txt"),
                                                        "properties.dat": os.path.join(CAP, "properties.dat")})
    if d:
        burn8("W8-o%d" % o, d)
d = run_leg("W8F", burning(INI, FAIL_B), {"phase.txt": os.path.join(CAP, "phase.txt"),
                                          "properties.dat": os.path.join(CAP, "properties.dat")})
if d:
    burn8("W8F", d, True)

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] euler-at-rest: a drop at rest deposits its count and mass by residence time and its temperature at the "
      "mass-weighted mean of its segments' end states (the end before a phase jump; the whole mass of a drop with its "
      "oxide; the last accepted state of a failed segment), at both gas orders; the count, mass and momentum are "
      "continuous through the speed, the energy steps across the path threshold by the path mean less the time mean")

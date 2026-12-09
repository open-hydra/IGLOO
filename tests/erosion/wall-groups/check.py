#!/usr/bin/env python3
"""
wall-groups -- the wall-variables groups of OUTPUT/wall.tec and the injection records (OUTPUT/injection-<mat>.dat).

wall-flux's box and streams (INPUT symlinked): five assigned NoDrag/NoHeat streams on straight lines, four of them
ending on face 2 (x = 0.15, code 301), material A in two groups and B in one. [IGLOO-IO] wall-variables = mech thermo adim
and no [IGLOO-Erosion]. Per wall cell and material every group value is the mean over the parcels that hit the cell,
weighted by their mass flow: v = |u_p|, vn = its component along the face normal, alpha = asin(vn/v) [deg], d (mech);
T (thermo); We = rho vn^2 d/sigma, Oh = mu/sqrt(rho sigma d), Re = rho vn d/mu, St = rho vn d/(9 mu_gas) (adim).

Gates
  G0  the run ends normally; its log names one wall face and the three groups
  G1  wall.tec: x y z g-A g-B, then v vn alpha d, T, We Oh Re St, each for A and B; one zone B1F2, cell-centred values
  G2  g-<mat> per cell = the straight-line flux (wall-flux's W3)
  G3  mech, G4 thermo, G5 adim: every value per cell = the flow-weighted mean of the streams that hit it (1e-9;
      cell (2,2) takes streams 1 and 2: flows 1:2, different speed and angle), exactly 0 in the other cells
  G6  injection-<mat>.dat: groups x 5 records in one zone per group, each stream's [IGLOO-BC] position, velocity,
      temperature, diameter and flow, m_p = pi/6 rho d^3, npdot = mdot/m_p, ID = the stream's
  G7  ref-erosion/ (the deck plus [IGLOO-Erosion] model = none none): er-A er-B g-A g-B rdot, then the same groups
      with the same values (1e-12: the sums' order under OpenMP)
  G8  ref-plain/ (no wall-variables, out-injection = off): no wall.tec, no injection file, the same exit records
"""
import configparser
import math
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import datcols  # noqa: E402
import walltec  # noqa: E402

IGLOO = os.environ.get("IGLOO_EXE", os.path.abspath(os.path.join(HERE, "..", "..", "..", "bin", "IGLOO")))
LX, LY, LZ = 0.15, 0.05, 0.05
NY, NZ = 5, 5
DY, DZ = LY / NY, LZ / NZ
MATS = ("A", "B")
RHO = {"A": 2950.0, "B": 1000.0}         # two-mat's properties.dat: constant densities
MU_GAS = 1.8e-5                          # make_box_case.py's laminar viscosity
GROUPS = ["v", "vn", "alpha", "d", "T", "We", "Oh", "Re", "St"]
QNAMES = [f"{q}-{m}" for q in GROUPS for m in MATS]
NAMES = ["x", "y", "z", "g-A", "g-B"] + QNAMES
NAMES_ERO = ["x", "y", "z", "er-A", "er-B", "g-A", "g-B", "rdot"] + QNAMES
REL = 1.0e-9
REL_DAT = 2.0e-6                         # F12.6 and E13.6 prints


def fail(msg):
    print(f"[FAIL] {msg}")
    return 1


def floats(cfg, sec, key):
    return [float(v) for v in cfg.get(sec, key).split()]


def groups():
    with open(os.path.join(HERE, "INPUT", "phase.txt")) as fh:
        lines = [ln.split() for ln in fh.read().splitlines()[1:] if ln.strip()]
    return {ln[0]: int(ln[1]) for ln in lines}


def streams(cfg):
    """The five streams: position, velocity, flow, and the wall cell (j, k) each hits (None: a side face first)."""
    x, y, z = (floats(cfg, "IGLOO-BC", k) for k in ("x", "y", "z"))
    up, vp, wp, mdot = (floats(cfg, "IGLOO-BC", k) for k in ("up", "vp", "wp", "mdot"))
    out = []
    for s in range(len(x)):
        t_wall = (LX - x[s]) / up[s]
        t_side = math.inf
        for p0, v, top in ((y[s], vp[s], LY), (z[s], wp[s], LZ)):
            if v > 0.0:
                t_side = min(t_side, (top - p0) / v)
            elif v < 0.0:
                t_side = min(t_side, -p0 / v)
        cell = None
        if t_side >= t_wall:
            cell = (int((y[s] + vp[s] * t_wall) // DY) + 1, int((z[s] + wp[s] * t_wall) // DZ) + 1)
        out.append({"pos": (x[s], y[s], z[s]), "vel": (up[s], vp[s], wp[s]), "mdot": mdot[s], "cell": cell})
    return out


def expected(cfg, st, mat, ngr):
    """g and every group value per hit cell of one material: flow-weighted means over the streams."""
    d = floats(cfg, "IGLOO-BC", "diam")[0]
    temp = floats(cfg, "IGLOO-BC", "temp0")[0]
    im = MATS.index(mat)
    sig, mu = floats(cfg, "IGLOO-Phase", "sigma")[im], floats(cfg, "IGLOO-Phase", "mu-liq")[im]
    rho = RHO[mat]
    flow, sums = {}, {}
    for s in st:
        if s["cell"] is None:
            continue
        v = math.sqrt(sum(c * c for c in s["vel"]))
        vn = s["vel"][0]
        vals = {"v": v, "vn": vn, "alpha": math.degrees(math.asin(vn / v)), "d": d, "T": temp,
                "We": rho * vn * vn * d / sig, "Oh": mu / math.sqrt(rho * sig * d), "Re": rho * vn * d / mu,
                "St": rho * vn * d / (9.0 * MU_GAS)}
        c = s["cell"]
        flow[c] = flow.get(c, 0.0) + s["mdot"]
        acc = sums.setdefault(c, dict.fromkeys(GROUPS, 0.0))
        for q in GROUPS:
            acc[q] += s["mdot"] * vals[q]
    g = {c: ngr * f / (DY * DZ) for c, f in flow.items()}
    means = {q: {c: sums[c][q] / flow[c] for c in flow} for q in GROUPS}
    return g, means


def cell_values(zone, name):
    vals = zone["cells"][name]
    return {(j + 1, k + 1): vals[j + NY * k] for k in range(NZ) for j in range(NY)}


def compare(zone, name, exp):
    """Worst relative difference in the hit cells and the cells that should be 0 and are not."""
    got = cell_values(zone, name)
    worst = max(abs(got[c] - exp[c]) / abs(exp[c]) for c in exp)
    stray = [c for c in got if c not in exp and got[c] != 0.0]
    return worst, stray


def run_sibling(name, edit):
    """This input.ini through edit(), run on this case's INPUT/ into <name>/."""
    ref = os.path.join(HERE, name)
    shutil.rmtree(ref, ignore_errors=True)
    os.makedirs(os.path.join(ref, "OUTPUT"))
    os.symlink(os.path.join(HERE, "INPUT"), os.path.join(ref, "INPUT"))
    with open(os.path.join(HERE, "input.ini")) as fh:
        text = fh.read()
    with open(os.path.join(ref, "input.ini"), "w") as fh:
        fh.write(edit(text))
    with open(os.path.join(ref, "run_out.txt"), "w") as out, open(os.path.join(ref, "run_err.txt"), "w") as err:
        r = subprocess.run([IGLOO], cwd=ref, stdout=out, stderr=err)
    return ref, r.returncode


def exits(case):
    return {m: sorted(tuple(r.values()) for r in datcols.rows(os.path.join(case, "OUTPUT", f"outloc-{m}.dat")))
            for m in MATS}


def main():
    rc = 0
    cfg = configparser.ConfigParser(inline_comment_prefixes=(";",))
    cfg.read(os.path.join(HERE, "input.ini"))
    ngr = groups()
    st = streams(cfg)
    log = open(os.path.join(HERE, "run_out.txt")).read()
    err = open(os.path.join(HERE, "run_err.txt")).read() if os.path.exists(os.path.join(HERE, "run_err.txt")) else ""

    # G0 -------------------------------------------------------------------------------------------------------------
    want = [" [IGLOO] wall file: 1 block face(s) with wall cells (codes 301, 103, 104)",
            " [IGLOO] wall file groups: mech thermo adim"]
    if "Stop condition" not in log or err.strip() or any(w not in log.splitlines() for w in want):
        rc |= fail("G0 the run did not end normally, or its log lacks the wall-file lines")
    else:
        print("G0 the run ends normally; its log names 1 wall face and the groups mech thermo adim PASS")

    # G1 -------------------------------------------------------------------------------------------------------------
    try:
        wall = walltec.read(os.path.join(HERE, "OUTPUT", "wall.tec"))
    except (OSError, ValueError, AttributeError) as e:
        return rc | fail(f"G1 OUTPUT/wall.tec: {e}")
    zs = wall["zones"]
    z = zs[0] if zs else None
    if wall["names"] != NAMES or len(zs) != 1 or z["title"] != "B1F2" or (z["I"], z["J"], z["K"]) != (1, NY + 1, NZ + 1) \
            or z["centred"] != list(range(4, len(NAMES) + 1)):
        return rc | fail("G1 wall.tec: variables %s, zones %s" % (wall["names"], [(q["title"], q["I"], q["J"], q["K"])
                                                                               for q in zs]))
    print("G1 wall.tec: x y z g-A g-B and the 9 group values of A and B, one zone B1F2, cell-centred PASS")

    # G2-G5 ----------------------------------------------------------------------------------------------------------
    exp = {m: expected(cfg, st, m, ngr[m]) for m in MATS}
    gates = (("G2", "g", ["g"]), ("G3", "mech", ["v", "vn", "alpha", "d"]), ("G4", "thermo", ["T"]),
             ("G5", "adim", ["We", "Oh", "Re", "St"]))
    for gate, label, qs in gates:
        worst, stray = 0.0, []
        for m in MATS:
            for q in qs:
                w, s = compare(z, f"{q}-{m}", exp[m][0] if q == "g" else exp[m][1][q])
                worst = max(worst, w)
                stray += [(q, m, c) for c in s]
        if worst > REL or stray:
            rc |= fail(f"{gate} {label}: worst {worst:.2e}, nonzero outside the hit cells {stray}")
        else:
            print(f"{gate} {label} ({', '.join(qs)}) per cell and material = the flow-weighted mean of its streams: "
                  f"worst {worst:.1e} <= {REL:.0e}, exact 0 elsewhere PASS")

    # G6 -------------------------------------------------------------------------------------------------------------
    d = floats(cfg, "IGLOO-BC", "diam")[0]
    temp = floats(cfg, "IGLOO-BC", "temp0")[0]
    for m in MATS:
        try:
            zones = datcols.zones(os.path.join(HERE, "OUTPUT", f"injection-{m}.dat"))
        except (OSError, ValueError) as e:
            rc |= fail(f"G6 injection-{m}.dat: {e}")
            continue
        mp = math.pi / 6.0 * RHO[m] * d ** 3
        names = ["X", "Y", "Z", "U", "V", "W", "T", "d<sub>p", "m<sub>p", "mdot", "npdot", "ID"]
        bad = []
        if [datcols.group(q["title"]) for q in zones] != list(range(1, ngr[m] + 1)) \
                or any(q["names"] != names or len(q["rows"]) != len(st) for q in zones):
            bad.append("zones %s" % [(q["title"], len(q["rows"])) for q in zones])
        else:
            worst = 0.0
            for q in zones:
                for r, s in zip(q["rows"], st):
                    if r["ID"] != st.index(s) + 1:
                        bad.append(f"ID {r['ID']}")
                    got = [r[k] for k in names[:11]]
                    ref = list(s["pos"]) + list(s["vel"]) + [temp, d, mp, s["mdot"], s["mdot"] / mp]
                    worst = max(worst, max(abs(a - b) / max(abs(b), 1.0e-3) for a, b in zip(got, ref)))
            if worst > REL_DAT:
                bad.append(f"worst {worst:.2e}")
        if bad:
            rc |= fail(f"G6 injection-{m}.dat: {bad[:4]}")
        else:
            print(f"G6 injection-{m}.dat: {ngr[m]} group zone(s) x 5 records = the [IGLOO-BC] streams, m_p and npdot "
                  f"(worst {worst:.1e} <= {REL_DAT:.0e}) PASS")

    # G7 -------------------------------------------------------------------------------------------------------------
    ref, code = run_sibling("ref-erosion", lambda t: t + "\n[IGLOO-Erosion]\nmodel        = none none\n"
                                                         "wall-density = 1800.0\n")
    try:
        we = walltec.read(os.path.join(ref, "OUTPUT", "wall.tec"))
        ze = we["zones"][0]
        same = all(abs(a - b) <= 1.0e-12 * abs(b) for n in ["g-A", "g-B"] + QNAMES
                   for a, b in zip(ze["cells"][n], z["cells"][n]))
        zero = not any(any(ze["cells"][n]) for n in ("er-A", "er-B", "rdot"))
        if code or we["names"] != NAMES_ERO or not same or not zero:
            rc |= fail(f"G7 with [IGLOO-Erosion]: exit {code}, variables {we['names']}, same values {same}")
        else:
            print("G7 with [IGLOO-Erosion]: er-A er-B g-A g-B rdot, then the groups, the same values PASS")
    except (OSError, ValueError, AttributeError, IndexError, KeyError) as e:
        rc |= fail(f"G7 ref-erosion/OUTPUT/wall.tec: {e}")

    # G8 -------------------------------------------------------------------------------------------------------------
    ref, code = run_sibling("ref-plain", lambda t: t.replace("wall-variables = mech thermo adim", "out-injection = off"))
    out = os.listdir(os.path.join(ref, "OUTPUT"))
    extra = [f for f in out if f.startswith("wall") or f.startswith("injection")]
    if code or extra or exits(ref) != exits(HERE) or "wall file" in open(os.path.join(ref, "run_out.txt")).read():
        rc |= fail(f"G8 without the keys: exit {code}, files {extra}, or different exit records")
    else:
        print("G8 no wall-variables, out-injection = off: no wall.tec, no injection file, the same exit records PASS")

    if rc:
        print("[FAIL] wall-groups violation(s) -- see above.")
    return rc


if __name__ == "__main__":
    sys.exit(main())

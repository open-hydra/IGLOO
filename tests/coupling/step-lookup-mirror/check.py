#!/usr/bin/env python3
"""step-lookup-mirror: the stage lookup of a time-accurate step whose stage state lies past a symmetry plane: the ray
goes on from its crossing of the plane towards the mirrored state, so past the plane it meets the faces the stage's
straight path folded by the plane meets, and an outlet or a wall met then gives the boundary cell and the crossing
point of that path. stepdrive impact (one step: the IMPACT or PARCEL line, the BOOK line, the SRC lines of the last
stage), one parcel a run.

Decks (tools/make_box_case.py --no-inlet --ny 2 --nz 2 --ug 2 and the options of legs.json, built in OUTPUT/):
x[0,0.15] y[0,0.05] z[0,0.05], every face an outlet (400) but those the deck names: "row-out" and "row-wall" (4 x 2 x
2 cells, y = 0 a plane, x = 0.15 an outlet or a wall 301), the gas velocity along x 2 m/s in the row y < 0.025, 12
m/s above; "corner-out" and "corner-wall" the same with z = 0 a plane too; "col-out" and "col-wall" (15 x 2 x 2
cells, z = 0 a plane, y = 0.05 an outlet or a wall 301), the gas velocity along x 1 + 2.5 (i - 1) + 0.25 (i - 1)^2
m/s in column i. Stokes drag, no heat, material A of ../step-wall-faces, d 3e-5 m, N 1000, T 600 K.
  L1-L11, G1 per leg (legs.json; L6-L8 at gas order 2): the outcome line (IMPACT: exit code and face cell; PARCEL:
      in flight), the position (IMPACT 1e-10 m, PARCEL 1e-12 m), the velocity (PARCEL 1e-12 of |v|; IMPACT 1e-12 of
      |v| + |dv| minDist / L (N_r + sum over the planes crossed of |n_p . n_e| / |d . n_e|): past a face between cells
      and past a plane the walk goes on minDist off the crossing with the crossing's velocity, N_r such faces after
      the last mirror, n_p, n_e the plane's and the exit face's normals, d the path's direction at the exit, |dv| and
      L the step's velocity change and chord from the oracle),
      the gas's momentum books (1e-9 of the parcel's start momentum M |v0|), the last stage's deposit summed over the
      cells (1e-9 of its largest momentum component) and, at gas order 1, in the cell legs.json names alone
Usage: check.py <stepdrive>
"""
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import step_tools as st  # noqa: E402

SPEC = json.load(open(os.path.join(HERE, "legs.json")))
UG = 2.0
U_ROWS = (2.0, 12.0)
UX0, UX1, UX2 = 1.0, 2.5, 0.25
GAS = {"urow": lambda i, j, k: U_ROWS[j], "ux": lambda i, j, k: UX0 + UX1 * i + UX2 * i * i}
RHO, D, N = 2950.0, 3.0e-5, 1000.0
#: the walk's restart length past a face between cells (src/lib/obj_bc.f90 minDist)
MIND = 1.0e-12
TOL = {"IMPACT": 1.0e-10, "PARCEL": 1.0e-12}
TOL_V, TOL_BOOK, TOL_SRC = 1.0e-12, 1.0e-9, 1.0e-9


def deck(name, out):
    """Build deck name of legs.json in out/deck-<name>."""
    spec = SPEC["decks"][name]
    d = os.path.join(out, "deck-" + name)
    opts = SPEC["common"] + spec["options"]
    subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), d] + opts,
                   check=True, stdout=subprocess.DEVNULL)
    dims = {o: int(a) for o, a in zip(opts, opts[1:]) if o in ("--nx", "--ny", "--nz")}
    nx, ny, nz = dims["--nx"], dims["--ny"], dims["--nz"]
    assert float(opts[opts.index("--ug") + 1]) == UG
    st.set_gas_u(d, nx, ny, nz, UG, GAS[spec["gas"]])
    if spec["recode"]:
        f, old, new = spec["recode"]
        n = st.recode_face(d, f, old, new)
        assert n == {3: nx * nz, 4: nx * nz, 5: nx * ny, 6: nx * ny}[f], (name, n)
    for f, src in (("phase.txt", "../step-wall-faces/INPUT/phase.txt"),
                   ("properties.dat", "../../infrastructure/two-mat/INPUT/properties.dat")):
        os.symlink(os.path.join("..", "..", src), os.path.join(d, f))


def run(drv, leg, out, fails):
    """One stepdrive impact run of leg in out/<id>: its IMPACT lines of material 1, PARCEL lines, BOOK, SRC."""
    d = os.path.join(out, leg["id"])
    os.makedirs(os.path.join(d, "OUTPUT"))
    ini = open(os.path.join(HERE, "input.ini")).read()
    for a, b in (("drag          = NoDrag", "drag          = Stokes"),
                 ("gas-order      = 1", "gas-order      = %d" % leg["gas_order"])):
        assert ini.count(a) == 1, a
        ini = ini.replace(a, b)
    open(os.path.join(d, "input.ini"), "w").write(ini)
    with open(os.path.join(d, "pop.txt"), "w") as f:
        f.write("material group x y z u v w T d N\n")
        f.write("A 1 %r %r %r %r %r %r 600.0 %r %r\n" % (*leg["x0"], *leg["v0"], D, N))
    os.symlink(os.path.join("..", "deck-" + leg["deck"]), os.path.join(d, "INPUT"))
    here = os.getcwd()
    os.chdir(d)
    rc, so, se, log = st.run(drv, ["impact", leg["stages"], leg["dt"], 1, "OUTPUT/end.bin"], "impact", fails=fails)
    os.chdir(here)
    imp = []
    for ln in log:
        w = ln.split()
        if w and w[0] == "IMPACT" and w[1] == "1":
            imp.append(dict(code=int(w[5]), cell=[int(c) for c in w[6:10]], x=[float(c) for c in w[10:13]],
                            v=[float(c) for c in w[13:16]]))
    lg = st.parse_log(log)
    return dict(impact=imp, parcel=[p for p in lg["PARCEL"] if p["m"] == 1], book=lg["BOOK"], src=lg["SRC"])


def restarts(leg):
    """The fractions, along the folded path from the last mirror to the impact, of the faces between cells it
    crosses."""
    opts = SPEC["common"] + SPEC["decks"][leg["deck"]]["options"]
    n = {o: int(a) for o, a in zip(opts, opts[1:]) if o in ("--nx", "--ny", "--nz")}
    a, b = leg["step"]["last_mirror"], leg["x"]
    out = []
    for ax, (ln, m) in enumerate(zip((0.15, 0.05, 0.05), (n["--nx"], n["--ny"], n["--nz"]))):
        for k in range(1, m):
            q = k * ln / m
            if (a[ax] - q) * (b[ax] - q) < 0.0:
                out.append((q - a[ax]) / (b[ax] - a[ax]))
    return sorted(out)


def mirror_term(leg):
    """Sum over the planes the step crosses of |n_p . n_e| / |d . n_e| (box faces: 1 / |d along the exit's axis| per
    plane square to the exit face, else 0), d the direction from the last mirror to the impact."""
    a, b = leg["step"]["last_mirror"], leg["x"]
    ax = (leg["step"]["exit_face"] - 1) // 2
    dn = abs(b[ax] - a[ax]) / math.sqrt(sum((p - q) ** 2 for p, q in zip(a, b)))
    return sum(1 for f in leg["step"]["planes"] if (f - 1) // 2 == ax) / dn


def impact_limit(leg):
    """An IMPACT line's velocity limit [m/s]: past a face between two cells the walk goes on MIND ahead of the crossing,
    past a plane MIND off it along the normal, with the crossing's velocity, so the impact velocity, linear along the
    chord, falls short by up to MIND / L of the step's velocity change per such face after the last mirror and by the
    mirror term (L the chord, from the oracle's step). '' or why the bound does not hold (consecutive events closer
    than MIND)."""
    fr = restarts(leg)
    seg = math.sqrt(sum((p - q) ** 2 for p, q in zip(leg["step"]["last_mirror"], leg["x"])))
    gaps = [seg * (b - a) for a, b in zip([0.0] + fr, fr + [1.0])]
    why = "" if min(gaps) > MIND else "events %.1e m apart, under MIND" % min(gaps)
    vn = math.sqrt(sum(c * c for c in leg["v"]))
    mt = mirror_term(leg)
    return TOL_V * vn + (len(fr) + mt) * leg["step"]["dv"] * MIND / leg["step"]["chord"], len(fr), mt, why


def judge(leg, r):
    """'' when the run gives leg's values within the tolerances, else what differs; and a summary line."""
    lab = leg["id"]
    if leg["line"] == "IMPACT":
        if len(r["impact"]) != 1 or r["parcel"]:
            return "%s: %d IMPACT and %d PARCEL lines (one IMPACT expected)" % (lab, len(r["impact"]),
                                                                           len(r["parcel"])), ""
        got = r["impact"][0]
        if got["code"] != leg["exit_code"] or got["cell"] != leg["cell"]:
            return "%s: exit code %d in face cell %s, expected %d in %s" % (lab, got["code"], got["cell"],
                                                                           leg["exit_code"], leg["cell"]), ""
    else:
        if len(r["parcel"]) != 1 or r["impact"]:
            return "%s: %d PARCEL and %d IMPACT lines (one PARCEL expected)" % (lab, len(r["parcel"]),
                                                                           len(r["impact"])), ""
        got = r["parcel"][0]
    if not r["book"]:
        return "%s: no BOOK line" % lab, ""
    ex = max(abs(a - b) for a, b in zip(got["x"], leg["x"]))
    ev = max(abs(a - b) for a, b in zip(got["v"], leg["v"])) / math.sqrt(sum(c * c for c in leg["v"]))
    P0 = N * math.pi / 6.0 * RHO * D ** 3 * math.sqrt(sum(c * c for c in leg["v0"]))
    eb = max(abs(r["book"][-1][k] - leg["book"][k]) for k in range(3)) / P0
    tot = [sum(q[k] for _, q in r["src"]) for k in range(3)]
    big = max(abs(c) for c in leg["src_total"][:3])
    es = max(abs(tot[k] - leg["src_total"][k]) for k in range(3)) / big
    cells = sorted(c[1:] for c, q in r["src"] if any(v != 0.0 for v in q[:3]))
    line = "  %s (%s, order %d, %d stages): %s, |dx| %.1e m, |dv| %.1e of |v|, books %.1e of M|v0|, deposit %.1e " \
           "in %s" \
        % (lab, leg["deck"], leg["gas_order"], leg["stages"], leg["line"], ex, ev, eb, es, cells)
    bad = []
    if not ex <= TOL[leg["line"]]:
        bad.append("position %.3e m (%.0e)" % (ex, TOL[leg["line"]]))
    if leg["line"] == "IMPACT":
        lim, nr, mt, why = impact_limit(leg)
        dvn = math.sqrt(sum((a - b) ** 2 for a, b in zip(got["v"], leg["v"])))
        line += "; |v - v_oracle| %.3e m/s, %.3f of its limit (%d faces between cells after the mirror, mirror term " \
                "%.3f)" % (dvn, dvn / lim, nr, mt)
        if why:
            bad.append("the velocity limit does not hold: " + why)
        elif not dvn <= lim:
            bad.append("velocity %.3e m/s (%.3e): %r, expected %r" % (dvn, lim, got["v"], leg["v"]))
    elif not ev <= TOL_V:
        bad.append("velocity %.3e of |v| (%.0e): %r, expected %r" % (ev, TOL_V, got["v"], leg["v"]))
    if not eb <= TOL_BOOK:
        bad.append("momentum books %.3e of M|v0| (%.0e)" % (eb, TOL_BOOK))
    if not es <= TOL_SRC:
        bad.append("deposit %.3e of its largest component (%.0e)" % (es, TOL_SRC))
    if leg["gas_order"] == 1 and cells != [tuple(leg["src_cell"])]:
        bad.append("deposit in cells %s, expected %s alone" % (cells, [tuple(leg["src_cell"])]))
    return ("%s: %s" % (lab, "; ".join(bad)) if bad else ""), line


def main():
    drv = os.path.abspath(sys.argv[1])
    out = os.path.join(HERE, "OUTPUT")
    fails = []
    for name in sorted({leg["deck"] for leg in SPEC["legs"]}):
        deck(name, out)
    for leg in SPEC["legs"]:
        r = run(drv, leg, out, fails)
        bad, line = judge(leg, r)
        if line:
            print(line)
        if bad:
            fails.append(bad)
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        return 1
    print("[PASS] step-lookup-mirror: past a plane the stage lookup goes on from the crossing, %d legs"
          % len(SPEC["legs"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())

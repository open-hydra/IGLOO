#!/usr/bin/env python3
"""step-wrap-corner: the end of a time-accurate step whose chord passes a periodic face (201) and a symmetry plane (300)
whose mirror image lies past another face of the corner, on a box that is neither a wedge nor a planar slab: past the
periodic face the walk goes on from the partner face; the image past the other face sends the step's chord, as the
walk took it (on the partner's side of the periodic face), to a second round from its crossing of the plane. stepdrive
impact (the PARCEL, FREE and IMPACT lines; the exit records; the population file's slots).

Decks (tools/make_box_case.py, built in OUTPUT/): x[0,0.15] y[0,0.05] z[0,0.05], 3 x 3 x 3 cells, the gas at 2 m/s along
x; y = 0 and y = 0.05 a periodic pair (201), x = 0.15 a symmetry plane (300), x = 0 and z = 0 outlets (400); z = 0.05
a second symmetry plane ("corner") or an outlet ("corner-out"). One parcel per leg, NoDrag, one stage, one step of
1e-3 s:
  G0  each leg's chord, as a straight line, crosses the boundary faces in the order its label names, within the step;
      no crossing of a face, between two cells or on the boundary, lies within 5e-4 m of a cell edge; the start and
      the end in flight lie at least 5e-4 m off every face and every plane through the cell centres (gas order 2's
      dual faces): no step is a tie
  M1  "corner", gas orders 1 and 2, 1 and 4 threads: per leg the end state against the straight line x0 + v0 dt
      wrapped by the period and mirrored at both planes (position 1e-12 m, velocity 1e-12 of |v|); the population
      file's slot in the cell that holds it; one PARCEL line per leg, no FREE line, no IMPACT line, no exit record, no
      'no cell holds' warning. The end state is the start moved, translated by the period and mirrored (2 c - x):
      rounding only, a few roundings of coordinates below 0.2 m (ulp 2.8e-17), so 1e-12 leaves four orders of
      magnitude; the mirrors flip the velocity's signs exactly (the face normals are axis-aligned)
  M2  "corner-out", the same runs: per leg one IMPACT line, the exit code 400, the face cell and the position (1e-10
      m) and velocity (1e-12 of |v|) of the folded, wrapped straight line at z = 0.05; one FREE line and one exit
      record (code 400) per leg, no PARCEL line, no warning. The exit point is the crossing of the second round's
      chord, which starts 1e-12 m (minDist) off the plane x = 0.15: ../step-chord-walk's tolerance (1e-10 m)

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

LX, LY, LZ = 0.15, 0.05, 0.05
NC = 3
DX = (LX / NC, LY / NC, LZ / NC)
UG, DT, D0 = 2.0, 1.0e-3, 2.0e-5
MARGIN = 5.0e-4
TOL = {"end": (1.0e-12, 1.0e-12), "exit": (1.0e-10, 1.0e-12)}
BOX = ["--no-inlet", "--nx", "3", "--ny", "3", "--nz", "3", "--ug", repr(UG), "--periodic-y", "--outlet-code", "300"]
#: deck: (make_box_case options, the code of each face: 1 x = 0, 2 x = 0.15, 3 y = 0, 4 y = 0.05, 5 z = 0, 6 z = 0.05)
DECKS = {"corner": (BOX + ["--sym-face", "6"], {1: 400, 2: 300, 3: 201, 4: 201, 5: 400, 6: 300}),
         "corner-out": (BOX, {1: 400, 2: 300, 3: 201, 4: 201, 5: 400, 6: 400})}
#: deck -> [(label, the boundary faces the chord crosses in order, x0, v0)]
LEGS = {"corner": [("Y1", "periodic, plane x", (0.1213, 0.0441, 0.0123), (40.0, 26.0, 15.0)),
                   ("Y2", "periodic, plane x, plane z", (0.1213, 0.0441, 0.0347), (40.0, 26.0, 20.0)),
                   ("Y3", "plane x, periodic, plane z", (0.1389, 0.0347, 0.0353), (40.0, 30.0, 20.0)),
                   ("Y4", "periodic y = 0, plane x, plane z", (0.1213, 0.0059, 0.0347), (40.0, -26.0, 20.0))],
        "corner-out": [("Y5", "periodic, plane x, outlet z", (0.1213, 0.0441, 0.0347), (40.0, 26.0, 20.0)),
                       ("Y6", "periodic y = 0, plane x, outlet z", (0.1213, 0.0059, 0.0347), (40.0, -26.0, 20.0)),
                       ("Y7", "plane x, periodic, outlet z", (0.1389, 0.0347, 0.0353), (40.0, 30.0, 20.0))]}
fails = []


def closed(dk, x0, v0):
    """The outcome of the straight line through x0 at v0, wrapped by the period along y and mirrored at x = LX: on
    "corner" ('end', 0, x, v) at the step's end, mirrored at z = LZ too; on "corner-out" ('exit', 400, x, v) at
    z = LZ."""
    t = DT if dk == "corner" else (LZ - x0[2]) / v0[2]
    x = [x0[k] + v0[k] * t for k in range(3)]
    v = list(v0)
    x[1] -= LY * math.floor(x[1] / LY)
    if x[0] > LX:
        x[0], v[0] = 2.0 * LX - x[0], -v[0]
    if dk == "corner-out":
        x[2] = LZ
        return "exit", 400, x, v
    if x[2] > LZ:
        x[2], v[2] = 2.0 * LZ - x[2], -v[2]
    return "end", 0, x, v


def geometry(dk, lab, seq, x0, v0):
    """G0 for one leg: its boundary crossings in order, the edge and tie margins."""
    tend = DT if dk == "corner" else (LZ - x0[2]) / v0[2]
    e = [x0[k] + v0[k] * tend for k in range(3)]
    cross = []        # (t, axis, plane index) of the unbounded line with every grid plane up to the step's end or exit
    for a in range(3):
        lo, hi = sorted((x0[a], e[a]))
        for i in range(math.floor(lo / DX[a]) - 1, math.ceil(hi / DX[a]) + 2):
            t = (i * DX[a] - x0[a]) / v0[a]
            if 0.0 < t < DT and t <= tend:
                cross.append((t, a, i))
    cross.sort()
    names = []        # past a plane the unbounded line crosses the mirrored grid: i = 2 NC is the outlet's image
    for t, a, i in cross:
        if a == 1 and i % NC == 0:
            names.append("periodic" if v0[1] > 0 else "periodic y = 0")
        elif a == 2 and i == NC:
            names.append("plane z" if dk == "corner" else "outlet z")
        elif a == 0 and i == NC:
            names.append("plane x")
        elif a != 1 and (i <= 0 or i >= 2 * NC):
            names.append("outlet " + "xyz"[a])
    if ", ".join(names) != seq:
        fails.append("G0 %s: the chord crosses %s, its label says %s" % (lab, ", ".join(names), seq))
    edge = min(abs(r - round(r)) * DX[b] for t, a, i in cross for b in range(3) if b != a
               for r in [(x0[b] + v0[b] * t) / DX[b]])
    # the unbounded end stands for the folded one: LX = NC DX, LZ = NC DZ and LY = NC DY, so the mirrors and the wrap
    # map faces to faces and centre planes to centre planes
    tie = min(min(abs(r - round(r)), abs(r - 0.5 - math.floor(r))) * DX[k] for p in ((x0, e) if dk == "corner" else
                                                                                    (x0,)) for k in range(3)
              for r in [p[k] / DX[k]])
    if not (edge >= MARGIN and tie >= MARGIN):
        fails.append("G0 %s: a crossing %.2e m from a cell edge, the start or the end %.2e m from a face or a centre "
                     "plane (at least %.0e)" % (lab, edge, tie, MARGIN))
    return len(cross), edge, tie


def deck(dk):
    opts, codes = DECKS[dk]
    d = os.path.join(HERE, "OUTPUT", "deck-" + dk)
    subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), d] + opts, check=True,
                   stdout=subprocess.DEVNULL)
    got = {}
    for ln in open(os.path.join(d, "bc.txt")):
        w = ln.split()
        if len(w) == 6 and all(c.lstrip("-").isdigit() for c in w):
            got.setdefault(int(w[1]), set()).add(int(w[5]))
    if got != {f: {c} for f, c in codes.items()}:
        fails.append("deck %s: bc.txt face codes %r, expected %r" % (dk, got, codes))
    for f, src in (("phase.txt", "../step-wall-faces/INPUT/phase.txt"),
                   ("properties.dat", "../../infrastructure/two-mat/INPUT/properties.dat")):
        os.symlink(os.path.join("..", "..", src), os.path.join(d, f))


def run(dk, tag, order, threads):
    """One stepdrive impact run of a deck's legs: per ID the PARCEL and IMPACT lines, the FREE lines, the exit records,
    the warnings, the population file's live slots."""
    d = os.path.join(HERE, "OUTPUT", tag)
    os.makedirs(os.path.join(d, "OUTPUT"))
    ini = open(os.path.join(HERE, "input.ini")).read()
    a = "gas-order      = 1"
    if ini.count(a) != 1:
        fails.append("%s: input.ini holds %r %d times" % (tag, a, ini.count(a)))
    open(os.path.join(d, "input.ini"), "w").write(ini.replace(a, "gas-order      = %d" % order))
    with open(os.path.join(d, "pop.txt"), "w") as f:
        f.write("material group x y z u v w T d N\n")
        for _, _, x0, v0 in LEGS[dk]:
            f.write("A 1 %r %r %r %r %r %r 600.0 %r 1000.0\n" % (*x0, *v0, D0))
    os.symlink(os.path.join("..", "deck-" + dk), os.path.join(d, "INPUT"))
    here = os.getcwd()
    os.chdir(d)
    rc, out, err, log = st.run(DRV, ["impact", 1, DT, 1, "OUTPUT/end.bin"], "impact", threads=threads, fails=fails)
    os.chdir(here)
    lg = st.parse_log(log)
    res = {}
    for p in lg["PARCEL"]:
        res.setdefault(p["ID"], []).append(dict(kind="end", code=0, cell=None, x=p["x"], v=p["v"]))
    for ln in log:
        w = ln.split()
        if w[:1] == ["IMPACT"]:
            res.setdefault(int(w[4]), []).append(dict(kind="exit", code=int(w[5]), cell=[int(c) for c in w[6:10]],
                                                      x=[float(c) for c in w[10:13]], v=[float(c) for c in w[13:16]]))
    exits = []
    bins = os.path.join(d, "OUTPUT", "outloc-A.bin")
    if os.path.isfile(bins):
        exits = sorted((int(r["ID"]), int(r["bc"])) for r in ipf.read(bins)[1])
    slots = {}
    try:
        _, _, mats = st.decode_pop(os.path.join(d, "OUTPUT", "end.bin"))
        for _, groups in mats:
            for _, sl in groups:
                for s in sl:
                    if s["time"] >= 0.0:
                        slots.setdefault(s["ID"], []).append(s["i"])
    except (OSError, ValueError, IndexError, KeyError) as exc:
        fails.append("%s: OUTPUT/end.bin unreadable: %s" % (tag, exc))
    warn = [ln.strip() for ln in out.splitlines() if "no cell holds" in ln]
    return dict(rc=rc, res=res, free=sorted(f[3] for f in lg["FREE"]), exits=exits, slots=slots, warn=warn)


def vnorm(v):
    return math.sqrt(sum(c * c for c in v))


def main():
    global DRV
    DRV = os.path.abspath(sys.argv[1])
    shutil.rmtree(os.path.join(HERE, "OUTPUT"), ignore_errors=True)
    os.makedirs(os.path.join(HERE, "OUTPUT"))
    for dk, legs in LEGS.items():
        for lab, seq, x0, v0 in legs:
            n, edge, tie = geometry(dk, lab, seq, x0, v0)
            print("  G0 %-3s %-34s %d face crossings, %.2e m off a cell edge, start%s %.2e m off a face or a centre "
                  "plane" % (lab, seq, n, edge, " and end" if dk == "corner" else "", tie))
        deck(dk)
    worst = {"end": [0.0, 0.0], "exit": [0.0, 0.0]}
    for order in (1, 2):
        for threads in (1, 4):
            for dk, legs in LEGS.items():
                gate = "M1" if dk == "corner" else "M2"
                tag = "%s-o%d-t%d" % (dk, order, threads)
                r = run(dk, tag, order, threads)
                ids = list(range(1, len(legs) + 1))
                want = ([], [], []) if dk == "corner" else (ids, [(i, 400) for i in ids], [])
                if (r["free"], r["exits"], r["warn"]) != want:
                    fails.append("%s %s: FREE lines for IDs %r, exit records (ID, bc) %r, warnings %r; expected %r" % (
                        gate, tag, r["free"], r["exits"], r["warn"][:1], want))
                for i, (lab, seq, x0, v0) in enumerate(legs, 1):
                    kind, code, x, v = closed(dk, x0, v0)
                    cell = [min(NC, int(x[k] / DX[k]) + 1) for k in range(3)]
                    cell = [1] + cell if kind == "end" else [1, 6, cell[0], cell[1]]
                    tx, tv = TOL[kind]
                    outs = r["res"].get(i, [])
                    if len(outs) != 1 or outs[0]["kind"] != kind:
                        fails.append("%s %s %s (%s): outcomes %r, expected one %s" % (
                            gate, tag, lab, seq, [(o["kind"], o["code"], o["x"]) for o in outs], kind))
                        continue
                    got = outs[0]
                    ex = max(abs(got["x"][k] - x[k]) for k in range(3))
                    ev = max(abs(got["v"][k] - v[k]) for k in range(3)) / vnorm(v)
                    worst[kind] = [max(worst[kind][0], ex), max(worst[kind][1], ev)]
                    where = r["slots"].get(i) if kind == "end" else got["cell"]
                    print("  %s %s %-3s %-34s %s bc %3d (%.6f %.6f %.6f) v (%.3f %.3f %.3f): %.1e m, %.1e of |v|; "
                          "cell %s" % (gate, tag, lab, seq, kind, got["code"], *got["x"], *got["v"], ex, ev, where))
                    if not (got["code"] == code and ex <= tx and ev <= tv):
                        fails.append("%s %s %s (%s): %s bc %d (%.9f %.9f %.9f) v (%.6f %.6f %.6f), the closed form "
                                     "bc %d (%.9f %.9f %.9f) v (%.6f %.6f %.6f): %.2e m, %.2e of |v|" % (
                                         gate, tag, lab, seq, kind, got["code"], *got["x"], *got["v"], code, *x, *v,
                                         ex, ev))
                    if where != ([cell] if kind == "end" else cell):
                        fails.append("%s %s %s (%s): %s %r, expected %r" % (
                            gate, tag, lab, seq, "the population file's slot in cell(s)" if kind == "end" else
                            "the exit face cell", where, cell))
    print("  M1 every run: the largest deviation %.1e m, %.1e of |v|; M2: %.1e m, %.1e of |v|" % (
        *worst["end"], *worst["exit"]))
    if fails:
        for f in fails:
            print("[FAIL] " + f)
        print("[FAIL] %d failures" % len(fails))
        sys.exit(1)
    print("[PASS] step-wrap-corner: a step past a periodic face and a plane whose image lies past another face ends at "
          "the closed form")


main()

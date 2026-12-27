#!/usr/bin/env python3
"""Time-accurate block mode on a generated box (tests/coupling/ta-rank-*): one deck run at 1 rank and at 2 ranks
under its owner map, its 4-block twin at 1 rank and at 4 ranks (one block per rank), every run at 1 thread with the
same fixed step, and each multi-rank run compared with the 1-rank run of the same mesh.

    from ta_rank import Case, run_case

Comparisons (each a FAIL line naming the rule):
  pop     rank_compare.py --pop on the two OUTPUT directories: the population file's live slots keyed by (material,
          group, ID), every word exact, lastID equal; the exit records (outloc) as keyed multisets, exact
  books   each STEP line's parcel totals (mass, momentum 3, energy): |S_n - S_1| <= 2 g(n_p-1) A / (1 - g(n_p-1)),
          A the component's sum of magnitudes (BOOKABS), n_p the live parcels, g(k) = k u / (1 - k u), u = 2^-53
  offer   each STEP line's offer: relative difference <= 2 g(m) / (1 - g(m)), m = n_p + 2 at gas order 1, n_p + 19 at
          gas order 2 (n_p bounds the most parcels in one cell)
  src     tools/deposit_check.py on the two deposit dumps (every stage) and the last stage's SRC lines
  witness the n-rank run's last hand-over line: h = a + b + c, c = 0, a + b >= N_x (parcels in flight whose end block
          has another owner than their start block), N_x > 0 asserted on the 101 and 201 decks (two-faces' map 0,1,0
          returns its two-face crossings to the sender); the 1-rank run prints no such line
  srcrank (on request) every SRCRANK line: n > 0 values, d = 0 differ (every rank's sources are rank 0's)
  order   the n-rank run's exit records step by step (time non-decreasing), each step's by parcel ID (one group)
Non-vacuity, printed and asserted on each n-rank run: on each side of every rank face, at least one cell received a
deposit (the dump), and at least one parcel in flight crossed the face while its temperature differs from its cell's
gas (it exchanges heat with the gas)."""
import os
import re
import shutil
import subprocess
import sys

TOOLS = os.path.dirname(os.path.abspath(__file__))
TESTS = os.path.dirname(TOOLS)
sys.path.insert(0, TOOLS)
import block_run  # noqa: E402
import step_tools as st  # noqa: E402

U = 2.0 ** -53
LX = 0.15
TG, GRAD = 600.0, 1000.0           # the decks' gas: T = 600 K + 1000 K/m x at the cell centres
WITNESS = re.compile(r"\[IGLOO\] block mode: parcels handed over (\d+) \(stages (\d+), events (\d+), sweeps (\d+)\)")


def g(k):
    return k * U / (1.0 - k * U) if k > 0 else 0.0


class Case:
    """A deck: its generator options (beyond --blocks and --no-inlet), its owner map, gas order, population rows
    (x y z u v w T d N of material A), step dt, steps and stages, the physics ('stokes' or 'ballistic'). A deck not on
    the generator's slabs gives make(dd) (the mesh and gas in dd/INPUT), start(row) (a population row's block) and
    faces (the block pairs that meet); drv_args: the driver's options on every leg."""

    def __init__(self, name, blocks, owner, order, pop, dt, steps, stages=2, gen=(), physics="stokes",
                 srcranks=False, make=None, start=None, faces=None, drv_args=()):
        self.name, self.blocks, self.owner, self.order = name, blocks, owner, order
        self.pop, self.dt, self.steps, self.stages, self.gen = pop, dt, steps, stages, list(gen)
        self.physics, self.srcranks = physics, srcranks
        self.periodic = "--periodic-x" in self.gen
        self.witness = True
        self.make, self.start, self.faces, self.drv_args = make, start, faces, list(drv_args)


DRAG = {"stokes": "Stokes", "ballistic": "NoDrag", "henderson": "Henderson"}
HEAT = {"stokes": "Stokes", "ballistic": "NoHeat", "henderson": "Ranz-Marshall"}


def ini_text(case):
    s = open(os.path.join(TESTS, "coupling", "step-events-e1", "input.ini")).read()
    for old, new in (("gas-order      = 1\n", "gas-order      = %d\n" % case.order),
                     ("drag          = NoDrag\n", "drag          = %s\n" % DRAG[case.physics]),
                     ("heat-transfer = NoHeat\n", "heat-transfer = %s\n" % HEAT[case.physics])):
        if s.count(old) != 1:
            raise SystemExit("[FAIL] the template input.ini lacks %r" % old)
        s = s.replace(old, new)
    return s


def make_deck(dd, case, blocks):
    if case.make:
        case.make(dd)
        open(os.path.join(dd, "input.ini"), "w").write(ini_text(case))
    else:
        gen = ["--blocks", str(blocks), "--no-inlet"] + (["--ug", "0"] if case.physics == "ballistic" else
                                                         ["--gradient", str(GRAD)]) + case.gen
        block_run.box_deck(dd, gen, ini_text(case))
    with open(os.path.join(dd, "pop.txt"), "w") as f:
        f.write("material x y z u v w T d N\n")
        for r in case.pop:
            f.write("A " + " ".join(repr(float(v)) for v in r) + "\n")


def exchanging(q, nx=60):
    """The parcel's temperature differs from its cell's gas by more than 1e-3 K (it still takes heat from the gas)."""
    dx = LX / nx
    xc = (min(int(q["x"][0] / dx), nx - 1) + 0.5) * dx
    return abs(q["T"] - (TG + GRAD * xc)) > 1e-3


def start_block(x, blocks):
    return min(int(x / (LX / blocks)) + 1, blocks)


def start_of(case, pid, blocks):
    """The block parcel pid starts in (its population row)."""
    row = case.pop[pid - 1]
    return case.start(row) if case.start else start_block(row[0], blocks)


def leg(case, mpiexec, flag, drv, tag, blocks, nranks, owner, root):
    dd = os.path.join(root, tag)
    make_deck(dd, case, blocks)
    args = [drv] + (["--owner", owner] if owner else []) + ["--bookabs", "--deposits"]
    if case.srcranks:
        args += ["--source-ranks"]
    args += case.drv_args
    args += ["run", str(case.stages), repr(case.dt), str(case.steps), "OUTPUT/popout-end.bin"]
    rc, text = block_run.launch(mpiexec, flag, nranks if owner else 0, args, dd, "run")
    logs = [os.path.join(dd, "OUTPUT", "step-log.txt")]
    logs += sorted(os.path.join(dd, "OUTPUT", f) for f in os.listdir(os.path.join(dd, "OUTPUT"))
                   if f.startswith("step-log.rank"))
    return dict(dir=dd, rc=rc, text=text, root=read(logs[0]), parcels=parcels(logs), nranks=nranks if owner else 1,
                owner=[int(x) for x in owner.split(",")] if owner else [0] * blocks, blocks=blocks)


def exit_rows(path):
    """[(time, ID)] of an exit file's records in file order (text or binary)."""
    if path.endswith(".bin"):
        sys.path.insert(0, os.path.join(TESTS, "..", "scripts"))
        import igloo_particles as ipf
        return [(float(r["time"]), int(r["ID"])) for r in ipf.read(path)[1]]
    cols, out = None, []
    for line in open(path):
        w = line.split()
        if not w:
            continue
        if w[0].lower().startswith("variables"):
            cols = re.findall(r'"([^"]*)"', line)
        elif cols and len(w) == len(cols) and w[0][0] in "-0123456789.":
            out.append((float(w[cols.index("time")]), int(float(w[cols.index("ID")]))))
    return out


def read(path):
    return open(path).read().splitlines() if os.path.isfile(path) else []


def parcels(paths):
    """The PARCEL lines of every log given (the root log at one rank, the rank logs in block mode)."""
    out = []
    for p in paths:
        lg = st.parse_log(read(p))
        out += lg["PARCEL"]
    return out


stop_line = block_run.stop_line


def lines(log, key):
    return [ln.split() for ln in log if ln.startswith(key + " ")]


def compare(case, a, b, fails):
    tagb = "%d ranks (%d blocks)" % (b["nranks"], b["blocks"])
    for x in (a, b):
        if x["rc"] != 0:
            fails.append("%s: %s: the run exited %s: %s" % (case.name, os.path.basename(x["dir"]), x["rc"],
                                                            stop_line(x["text"])))
    if a["rc"] or b["rc"]:
        return
    if not block_run.witness(b["text"], b["nranks"]):
        fails.append("%s: %s: no rank witness 'MPI ranks = %d'" % (case.name, tagb, b["nranks"]))
    # pop and exit records
    p = subprocess.run([sys.executable, "-B", os.path.join(TOOLS, "rank_compare.py"), os.path.join(a["dir"], "OUTPUT"),
                        os.path.join(b["dir"], "OUTPUT"), "--pop"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    rcmp = p.stdout.decode()
    print("  %s %s rank_compare: %s" % (case.name, tagb, " | ".join(l for l in rcmp.splitlines() if l)[:400]))
    if p.returncode != 0 or "[PASS] popout-end.bin" not in rcmp:
        fails.append("%s: %s: rank_compare --pop: %s" % (case.name, tagb, [l for l in rcmp.splitlines()
                                                                           if "FAIL" in l][:3]))
    # order: block mode writes each step's exit records by group, then ID (one group per material in these decks)
    for f in sorted(os.listdir(os.path.join(b["dir"], "OUTPUT"))):
        if not (f.startswith("outloc-") and f.endswith((".dat", ".bin"))):
            continue
        rows = exit_rows(os.path.join(b["dir"], "OUTPUT", f))
        bad = [(r0, r1) for r0, r1 in zip(rows, rows[1:]) if r1[0] < r0[0] or (r1[0] == r0[0] and r1[1] <= r0[1])]
        multi = len([t for t in set(r[0] for r in rows) if sum(1 for r in rows if r[0] == t) > 1])
        print("  %s %s order %s: %d exit records, %d steps with more than one, %d out of (step, ID) order" %
              (case.name, tagb, f, len(rows), multi, len(bad)))
        if bad:
            fails.append("%s: %s: %s not in (step, ID) order: (time, ID) %r then %r" % (case.name, tagb, f, bad[0][0],
                                                                                       bad[0][1]))
    # books and offers
    sa, sb = lines(a["root"], "STEP"), lines(b["root"], "STEP")
    ka = lines(a["root"], "BOOKABS")
    if len(sa) != case.steps or len(sb) != case.steps or len(ka) != case.steps + 1:
        fails.append("%s: %s: %d and %d STEP lines, %d BOOKABS lines (expected %d, %d)" %
                     (case.name, tagb, len(sa), len(sb), len(ka), case.steps, case.steps + 1))
        return
    worst_b, worst_o, npmax = 0.0, 0.0, 0
    for s in range(case.steps):
        A = [float(v) for v in ka[s + 1][3:8]]
        npl = int(ka[s + 1][2])
        npmax = max(npmax, npl, int(ka[s][2]))
        ta, tb = [float(v) for v in sa[s][4:9]], [float(v) for v in sb[s][4:9]]
        for c in range(5):
            bound = 2 * g(npl - 1) * A[c] / (1 - g(npl - 1))
            d = abs(ta[c] - tb[c])
            if d > bound:
                fails.append("%s: %s: step %d book %d differs by %.3e > its bound %.3e" % (case.name, tagb, s + 1,
                                                                                          c, d, bound))
            if bound > 0:
                worst_b = max(worst_b, d / bound)
        m = npmax + (2 if case.order == 1 else 19)
        oa, ob = float(sa[s][3]), float(sb[s][3])
        bo = 2 * g(m) / (1 - g(m))
        do = abs(oa - ob) / max(abs(oa), 1e-300)
        worst_o = max(worst_o, do / bo)
        if do > bo:
            fails.append("%s: %s: step %d offer differs by %.3e relative > %.3e" % (case.name, tagb, s + 1, do, bo))
    print("  %s %s books: worst |S_n - S_1| / bound %.3f; offer: worst / bound %.3f (n_p up to %d)" %
          (case.name, tagb, worst_b, worst_o, npmax))
    # the largest drag time: a maximum over the parcels, exact
    ta_, tb_ = lines(a["root"], "TAU"), lines(b["root"], "TAU")
    if not ta_ or ta_ != tb_:
        fails.append("%s: %s: TAU %s against the 1-rank %s" % (case.name, tagb, tb_[-1:] if tb_ else None,
                                                               ta_[-1:] if ta_ else None))
    else:
        print("  %s %s TAU: %d lines, every one the 1-rank line (%s)" % (case.name, tagb, len(ta_), ta_[-1][1]))
    # sources
    dc = os.path.join(TOOLS, "deposit_check.py")
    p = subprocess.run([sys.executable, "-B", dc, os.path.join(a["dir"], "OUTPUT", "deposits.txt"),
                        os.path.join(b["dir"], "OUTPUT", "deposits.txt"), "--src",
                        os.path.join(a["dir"], "OUTPUT", "step-log.txt"), os.path.join(b["dir"], "OUTPUT", "step-log.txt"),
                        "--order", str(case.order)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = p.stdout.decode().strip().splitlines()
    print("  %s %s deposit_check: %s" % (case.name, tagb, (out or [""])[-1][:200]))
    if p.returncode != 0:
        fails.append("%s: %s: deposit_check: %s" % (case.name, tagb, [l for l in out if "FAIL" in l][:3]))
    # the witness and N_x
    if WITNESS.search(a["text"]):
        fails.append("%s: the 1-rank run printed a hand-over line" % case.name)
    w = WITNESS.findall(b["text"])
    nx = sum(1 for q in b["parcels"] if b["owner"][q["block"] - 1] !=
             b["owner"][start_of(case, q["ID"], b["blocks"]) - 1])
    if not w:
        print("  %s %s witness: no hand-over line, N_x %d" % (case.name, tagb, nx))
        if case.witness or nx > 0:
            fails.append("%s: %s: no hand-over line" % (case.name, tagb))
    else:
        h, sa_, ev, sw = (int(x) for x in w[-1])
        print("  %s %s witness: handed %d (stages %d, events %d, sweeps %d), N_x %d" % (case.name, tagb, h, sa_, ev,
                                                                                         sw, nx))
        if h != sa_ + ev + sw or sw != 0 or sa_ + ev < nx or (case.witness and nx <= 0):
            fails.append("%s: %s: witness h %d, a %d, b %d, c %d, N_x %d" % (case.name, tagb, h, sa_, ev, sw, nx))
    # non-vacuity: deposits on each side of each rank face, and an exchanging parcel across it
    dep = set()
    for ln in read(os.path.join(b["dir"], "OUTPUT", "deposits.txt")):
        wv = ln.split()
        if wv and wv[0] == "DEP" and int(wv[6]) > 0:
            dep.add(int(wv[1]))
    for f, f2 in case.faces or [(f, f + 1) for f in range(1, b["blocks"])]:
        if b["owner"][f - 1] == b["owner"][f2 - 1]:
            continue
        if case.faces:
            cross = [q for q in b["parcels"] if {start_of(case, q["ID"], b["blocks"]), q["block"]} == {f, f2}
                     and exchanging(q)]
        else:
            cross = [q for q in b["parcels"] if start_of(case, q["ID"], b["blocks"]) <= f < q["block"]
                     and exchanging(q)]
        print("  %s %s rank face %d|%d: deposits in block %d %s, in block %d %s; %d exchanging parcels across it" %
              (case.name, tagb, f, f2, f, f in dep, f2, f2 in dep, len(cross)))
        if case.physics == "stokes" and (f not in dep or f2 not in dep or not cross):
            fails.append("%s: %s: rank face %d|%d: deposits %s/%s, %d exchanging parcels across it" %
                         (case.name, tagb, f, f2, f in dep, f2 in dep, len(cross)))
    if case.periodic and b["owner"][-1] != b["owner"][0]:
        wrap = [q for q in b["parcels"] if start_block(case.pop[q["ID"] - 1][0], b["blocks"]) == b["blocks"]
                and q["block"] == 1 and exchanging(q)]
        print("  %s %s the 201 pair %d|1: deposits in block %d %s, in block 1 %s; %d exchanging parcels across it" %
              (case.name, tagb, b["blocks"], b["blocks"], b["blocks"] in dep, 1 in dep, len(wrap)))
        if b["blocks"] not in dep or 1 not in dep or not wrap:
            fails.append("%s: %s: the 201 pair: deposits %s/%s, %d exchanging parcels across it" %
                         (case.name, tagb, b["blocks"] in dep, 1 in dep, len(wrap)))
    if case.srcranks:
        for x, t in ((a, "1 rank"), (b, tagb)):
            sr = lines(x["root"], "SRCRANK")
            bad = [l for l in sr if int(l[3]) <= 0 or int(l[4]) != 0]
            print("  %s %s SRCRANK: %d lines, %d not (n > 0, d = 0)" % (case.name, t, len(sr), len(bad)))
            if len(sr) != case.steps * case.stages or bad:
                fails.append("%s: %s: %d SRCRANK lines (expected %d), %d bad: %s" %
                             (case.name, t, len(sr), case.steps * case.stages, len(bad), bad[:2]))


def ballistic(mpiexec, flag, drv, root, fails):
    """step-events-e1's deck and parcels (NoDrag, NoHeat, gas at rest) at 2 ranks under the map 0,1, judged by the
    closed forms of free flight: x^(n+1) = x^n + dt v exactly, 10 steps of 1e-4 s; the 101 parcel alive in block 2 at
    (0.0843, 0.025, 0.025), the 201 parcel wrapped to (0.03125, 0.0037, 0.025), the third gone at step 6 with one exit
    row (x 0.15, age 6e-4 s, bc 400, ID 3); positions and velocities to 1e-12."""
    dd = os.path.join(root, "ballistic")
    e1 = os.path.join(TESTS, "coupling", "step-events-e1")
    block_run.box_deck(dd, ["--blocks", "2", "--periodic-y", "--no-inlet", "--ug", "0"],
                       open(os.path.join(e1, "input.ini")).read())
    shutil.copy(os.path.join(e1, "pop.txt"), dd)
    rc, text = block_run.launch(mpiexec, flag, 2, [drv, "--owner", "0,1", "run", "2", "1e-4", "10", "OUTPUT/e.bin"],
                                dd, "run")
    if rc != 0 or not block_run.witness(text, 2):
        fails.append("ballistic: exit %d, witness %s: %s" % (rc, block_run.witness(text, 2),
                                                             block_run.stop_line(text)))
        return
    logs = sorted(os.path.join(dd, "OUTPUT", f) for f in os.listdir(os.path.join(dd, "OUTPUT"))
                  if f.startswith("step-log.rank"))
    alive = {q["ID"]: q for q in parcels(logs)}
    free = set()
    for lgp in logs:
        free |= {f[3] for f in st.parse_log(read(lgp))["FREE"]}
    want = {1: ((0.0843, 0.025, 0.025), (10.0, 0.0, 0.0), 2), 2: ((0.03125, 0.0037, 0.025), (0.0, 5.0, 0.0), 1)}
    for pid, (xe, ve, blk) in want.items():
        q = alive.get(pid)
        if q is None:
            fails.append("ballistic: parcel %d not in flight on any rank" % pid)
            continue
        dx = max(abs(u - w) for u, w in zip(q["x"], xe))
        dv = max(abs(u - w) for u, w in zip(q["v"], ve))
        print("  ballistic parcel %d: block %d, x (%.15f, %.15f, %.15f), |dx| %.1e, |dv| %.1e" %
              (pid, q["block"], *q["x"], dx, dv))
        if dx > 1e-12 or dv > 1e-11 or q["block"] != blk:
            fails.append("ballistic: parcel %d block %d x %r v %r (expected block %d, %r, %r)" %
                         (pid, q["block"], q["x"], q["v"], blk, xe, ve))
    if 3 in alive or 3 not in free:
        fails.append("ballistic: parcel 3 not ended (alive %s, freed %s)" % (3 in alive, 3 in free))
    rows = [ln.split() for ln in read(os.path.join(dd, "OUTPUT", "outloc-A.dat"))[2:] if ln.strip()]
    want_m = float("%.5e" % st.mass(2.0e-5, 100.0))
    ok = len(rows) == 1 and abs(float(rows[0][0]) - LX) <= 1e-6 and float(rows[0][6]) == want_m and \
        int(rows[0][8]) == 3 and st.rel(float(rows[0][9]), 6.0e-4) <= 1e-8 and int(rows[0][10]) == 400
    print("  ballistic exit rows: %s" % [" ".join(r[i] for i in (0, 6, 8, 9, 10)) for r in rows])
    if not ok:
        fails.append("ballistic: exit rows %r (expected one: x 0.15, M %.6e, ID 3, age 6e-4, bc 400)" % (rows, want_m))


def run_case(case, argv, extra=None):
    """check.py <mpiexec> <numproc-flag> <stepdrive>: the four legs and the two comparisons (extra: another leg)."""
    mpiexec, flag, drv = argv[1], argv[2], os.path.abspath(argv[3])
    here = os.getcwd()
    root = os.path.join(here, "OUTPUT")
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root)
    p = subprocess.run([sys.executable, "-B", os.path.join(TOOLS, "deposit_check.py"), "--selftest"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    fails = []
    if p.returncode != 0:
        fails.append("deposit_check.py --selftest: %s" % p.stdout.decode().strip().splitlines()[-1:])
    twin = ",".join(str(r) for r in range(4))
    a = leg(case, mpiexec, flag, drv, "n1", case.blocks, 1, None, root)
    b = leg(case, mpiexec, flag, drv, "n%d" % (max(case.owner) + 1), case.blocks, max(case.owner) + 1,
            ",".join(str(r) for r in case.owner), root)
    compare(case, a, b, fails)
    a4 = leg(case, mpiexec, flag, drv, "t1", 4, 1, None, root)
    b4 = leg(case, mpiexec, flag, drv, "t4", 4, 4, twin, root)
    compare(case, a4, b4, fails)
    if extra:
        extra(mpiexec, flag, drv, root, fails)
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] %s: 1 vs %d ranks and, on the 4-block twin, 1 vs 4 ranks" % (case.name, max(case.owner) + 1))


# The decks (populations x y z u v w T d N; T in K, d in m): each parcel starts off the cell faces; the 2- and 3-block
# decks' rank faces at x = 0.075 (0.05, 0.1), the 4-block twin's at 0.0375, 0.075, 0.1125.
P101 = [(0.0680, 0.0237, 0.0262, 10.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0),
        (0.0595, 0.0313, 0.0188, 10.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0),
        (0.0805, 0.0163, 0.0337, -10.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0),
        (0.0300, 0.0412, 0.0213, 10.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0),
        (0.1052, 0.0288, 0.0137, 10.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0),
        (0.1405, 0.0262, 0.0362, 10.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0),
        (0.0123, 0.0137, 0.0412, 5.0, 3.0, 0.0, 600.0, 2.0e-5, 100.0)]
P201 = [(0.1435, 0.0237, 0.0262, 10.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0),
        (0.1472, 0.0313, 0.0188, 10.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0),
        (0.0688, 0.0163, 0.0337, 10.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0),
        (0.0322, 0.0412, 0.0213, 10.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0),
        (0.1081, 0.0288, 0.0137, 10.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0)]
P2F = [(0.0031, 0.0237, 0.0262, 10.0, 0.0, 0.0, 600.0, 2.0e-4, 100.0),
       (0.0212, 0.0313, 0.0188, 10.0, 0.0, 0.0, 600.0, 2.0e-4, 100.0),
       (0.0443, 0.0163, 0.0337, 10.0, 0.0, 0.0, 600.0, 2.0e-4, 100.0),
       (0.0488, 0.0412, 0.0213, 10.0, 0.0, 0.0, 600.0, 2.0e-4, 100.0)]
# offer: a small parcel in block 1 binds the offer (its cell's drag rate), a fast hot large one in block 2 sets the
# maxima of Re, Ma and Tp/Tg (Henderson's factor) and the largest drag time; -ord2: block 1's last cells bind it, their
# dual cells at x = 72.5 mm (a 7 um parcel of rank 0, 1e4 drops: the sum) and at the joint (a 5 um parcel of rank 1:
# the largest single rate, the cell maximum the ranks share)
POFF = [(0.0313, 0.0237, 0.0262, 10.0, 0.0, 0.0, 631.3, 5.0e-6, 100.0),
        (0.1137, 0.0263, 0.0237, 210.0, 0.0, 0.0, 15000.0, 2.0e-4, 100.0)]
POFF2 = [(0.0731, 0.0237, 0.0262, 10.0, 0.0, 0.0, 674.3, 7.0e-6, 1.0e4),
         (0.07575, 0.0237, 0.0262, 10.0, 0.0, 0.0, 675.8, 5.0e-6, 100.0),
         (0.1137, 0.0263, 0.0237, 210.0, 0.0, 0.0, 15000.0, 2.0e-4, 100.0)]
DECKS = {"101": dict(blocks=2, owner=[0, 1], pop=P101, dt=1.0e-4, steps=20),
         "offer": dict(blocks=2, owner=[0, 1], pop=POFF, pop2=POFF2, dt=2.0e-6, steps=10, physics="henderson"),
         "201": dict(blocks=2, owner=[0, 1], pop=P201, dt=1.0e-4, steps=20, gen=["--periodic-x"]),
         "two-faces": dict(blocks=3, owner=[0, 1, 0], pop=P2F, dt=6.0e-3, steps=2)}


def named(name):
    """The Case of ta-rank-<deck>[-ord2]: gas order 2 for -ord2; every rank's sources compared on 101-ord2."""
    key = name[len("ta-rank-"):]
    order = 2 if key.endswith("-ord2") else 1
    key = key[:-5] if order == 2 else key
    d = DECKS[key]
    c = Case(name, d["blocks"], d["owner"], order, d.get("pop2", d["pop"]) if order == 2 else d["pop"], d["dt"],
             d["steps"], gen=d.get("gen", ()), srcranks=(key == "101" and order == 2),
             physics=d.get("physics", "stokes"))
    c.witness = key in ("101", "201")
    return c

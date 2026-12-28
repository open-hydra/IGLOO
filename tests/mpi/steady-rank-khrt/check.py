#!/usr/bin/env python3
"""mpi-steady-rank-khrt[-ord2]: steady block mode with KH-RT breakup, children shed on both sides of the rank face.

    check.py <mpiexec> <numproc-flag> <blocksweep> [--ord2] --part <part>

Deck: tools/make_box_case.py --blocks 2 --stretch 14 --ug 200 --tg 300 --kv 0.5 --rp 1.8e-4
(breakup/khrt-e2e's gas: 200 m/s, 300 K; 25 drops of 0.36 mm at 100 m/s from block 1's inlet; block 1's 30 cells
along x over 10 mm, block 2's over 140 mm: the rank face at XF = 0.01 m, inside the reach where the drops shed: 1.5 to
15 mm from the inlet on the unstretched box), breakup/khrt-e2e's input.ini, phase and property files (Reitz KH-RT,
Schiller-Naumann drag), with a plane at x = 0.1 m, `[IGLOO-Parameters] time-end = 1.2e-3` s and `mollify = off`;
--ord2: gas order 2. The 4-block twin, at 1 and 4 ranks, is the unstretched box (the generator stretches two blocks
only): rank faces at 37.5, 75 and 112.5 mm, every child born in block 1. Legs and comparisons: tools/steady_rank.py;
a child's hand-overs count from where its parent's path reaches its first row.
D  child IDs, on every leg's last sweep: each child's ID is child_id(25, its parent's ID, its ordinal)
   (tools/child_ids.py, ordinals continuous whichever rank shed them); non-vacuity on the 2-block 1-rank leg:
   children born before x = XF and beyond it.
C  the shed cap (gas order 1 only): from the 1-rank leg L0 a parent P with c >= 1 children born before x = XF and at
   least one beyond, C the smallest such c; L1 (1 rank) and L2 (2 ranks) with IGLOO_TEST_MAX_SHED=C: L2 equals L1 by
   the sweep rules, no parent of L1 or L2 has more than C children; non-vacuity: L1's log holds P's
   'hit the per-call shed cap (C)', P's path reaches x > XF, L1 has fewer children than L0.
R  a gas that changes, then holds (gas order 1): 5 sweeps at 2 ranks with `--gas-ramp 2 -0.05` (U times 0.90 and 0.95
   in sweeps 1 and 2, the file's from sweep 3), against a 1-rank run on the file's gas. A parent's new piece and the
   arrival of its earlier piece shed children of one ID: the run ends; root's count of the
   particle-file items that share a key is above 0 in a sweep up to M + K = 3 and 0 from sweep 4 on; from sweep 4 on
   every particle file and the source field are the 1-rank sweep's; items of one key follow by the rank of the block
   their first row lies in (rank, then slot); the run at 2 threads per rank writes the same bytes and counts.
E  the Eulerian moments (gas order 1): the 2-block legs with `out-file = E+S`, 3 sweeps, by the same rules; from sweep
   K + 1 on the Eulerian field per cell and variable against the 1-rank one (steady_rank.compare_eul): the drops
   lose mass and shed children on both sides of the rank face.
X  hand-overs inherited at birth (gas order 1): 3 blocks cut at x = 1 mm (before the reach where the drops shed) and
   x = 123 mm (`make_box_case.py --xfaces`), `time-end = 8e-4` s (the parents end before the second face, children
   ahead of them past it), map 0,1,2 against 1 rank, 4 sweeps: every child is born after its parent's first
   hand-over and K = 2 by the rule is reached only by children (a path's own hand-overs are at most 1); the legs by
   the rules, the hand-over line's most of one parcel 2.
S  a parent shedding on three pieces, rank 0, rank 1, rank 0 again (gas order 1): a 1-rank probe on 3 blocks cut at
   x = 1 mm and XS = 10 mm picks the parent P with at least 4 children born before XS and one beyond whose 3rd and 4th
   births lie farthest apart, XA their mid-point; the deck cut at XA and XS, map 0,1,0, K = 2, 4 sweeps, the 2-rank leg
   against the 1-rank one by the rules (no particle-file items sharing a key from sweep K + 1 on) and every child's
   ID by D's rule; non-vacuity on the 1-rank leg: P's children 3 before XA, at least 1 between XA and XS, at least 1
   beyond XS. The third piece's children take their ordinals after both earlier pieces' sheds (the hand-over adds
   each piece's to the parcel's count): counting only the last piece's gives two children one ID.
Parts, one ctest entry each (an entry runs its own 1-rank legs): b2 (the 2-block legs and D), b4 (the 4-block twin and
D), and at gas order 1 cap (C, with its own uncapped 1-rank leg L0), ramp (R), euler (E), cut (X), shed (S); at gas
order 2 b2
on 3 sweeps and bin (B: the 2-block legs with binary particle files, 3 sweeps). A 1-rank leg runs 2 sweeps (sweep 2
the bytes of sweep 1, asserted) and stands for the later ones."""
import copy
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402
import child_ids  # noqa: E402
import datcols  # noqa: E402
import make_box_case as mbc  # noqa: E402
import steady_rank as sr  # noqa: E402

N0 = 25
STRETCH = 14.0
XF = mbc.node_x(mbc.NX // 2, mbc.NX, STRETCH, mbc.LX / mbc.NX)
GEN = ["--ug", "200", "--tg", "300", "--kv", "0.5", "--rp", "1.8e-4"]
XC, TC = (0.001, 0.123), 8e-4   # the cut's rank faces and time-end
XS = 0.01                       # the shed deck's second face


def case(order):
    return sr.Case("steady-rank-khrt" + ("-ord2" if order == 2 else ""), "breakup/khrt-e2e", 2, "0,1", order,
                   sweeps=5, K=1, K4=3, gen={2: ["--stretch", repr(STRETCH)] + GEN, 4: GEN}, bounds={2: [XF]},
                   replace=(("gas-order    = 1\n", "gas-order    = %d\nmollify      = off\n" % order),
                            ("out-file    = S\n", "out-file    = S\nplane-x     = 0.1\n")),
                   add="[IGLOO-Parameters]\ntime-end = 1.2e-3\n", folder="steady-rank-khrt", ref_sweeps=2)


def last_traj(lg, c):
    return os.path.join(lg["dir"], "OUTPUT", "trajectories-A%s.dat" % sr.sweep_tag(c.sweeps))


def births(path):
    """{parent ID: [first-row x of each child]} and the children count."""
    out, n = {}, 0
    for z in datcols.parcel_zones(path):
        if z["parent"] and z["image"] == 0 and z["segment"] == 0:
            out.setdefault(z["parent"], []).append(z["rows"][0]["X"])
            n += 1
    return out, n


def ids(c, legs, fails):
    for tag, lg in sorted(legs.items()):
        try:
            zs = datcols.parcel_zones(last_traj(lg, c))
        except (OSError, ValueError) as e:
            fails.append("D %s: %s" % (tag, e))
            continue
        bad, late = child_ids.check_zones(zs, N0)
        kids = [z for z in zs if z["parent"] and z["image"] == 0 and z["segment"] == 0]
        before = sum(1 for z in kids if z["rows"][0]["X"] < XF)
        print("  D %s: %d children (%d born before x = XF, %d beyond), %d off the rule" %
              (tag, len(kids), before, len(kids) - before, len(bad)))
        if bad:
            fails.append("D %s: child IDs off the rule, e.g. ID %d parent %d ordinal %d (rule %d)" % ((tag,) + bad[0]))
        if lg["nranks"] == 1 and lg["blocks"] == 2 and (before == 0 or before == len(kids)):
            fails.append("D %s: no children on one side of x = XF" % tag)


def cap(c, argv, fails):
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    root = os.path.join(sr.TESTS, "mpi", c.folder, "OUTPUT", c.name)
    l0 = sr.leg(c, mpiexec, flag, drv, "cap-n0", 2, 1, None, root)
    if l0["rc"] != 0:
        fails.append("C cap-n0: exit %s: %s" % (l0["rc"], block_run.stop_line(l0["text"])))
        return
    sr.ref_check(l0, fails, "C ")
    kids, n0 = births(last_traj(l0, c))
    cand = [(sum(1 for x in xs if x < XF), p) for p, xs in kids.items()
            if any(x < XF for x in xs) and any(x >= XF for x in xs)]
    if not cand:
        fails.append("C: no parent with children born on both sides of x = XF in L0")
        return
    C, P = min(cand)
    print("  C: parent %d, cap C = %d (its children before x = XF), L0 %d children" % (P, C, n0))
    os.environ["IGLOO_TEST_MAX_SHED"] = str(C)
    try:
        l1 = sr.leg(c, mpiexec, flag, drv, "cap-n1", 2, 1, None, root)
        sr.ref_check(l1, fails, "C ")
        l2 = sr.leg(c, mpiexec, flag, drv, "cap-n2", 2, 2, "0,1", root)
    finally:
        del os.environ["IGLOO_TEST_MAX_SHED"]
    for lg in (l1, l2):
        if lg["rc"] != 0:
            fails.append("C %s: exit %s: %s" % (lg["tag"], lg["rc"], block_run.stop_line(lg["text"])))
            return
    sr.compare(c, l1, l2, c.K, fails)
    k1, n1 = births(last_traj(l1, c))
    k2, n2 = births(last_traj(l2, c))
    most = max([len(v) for v in list(k1.values()) + list(k2.values())] or [0])
    warn = "hit the per-call shed cap (%d)" % C
    reach = max((r["X"] for z in datcols.parcel_zones(last_traj(l1, c)) if z["id"] == P for r in z["rows"]),
                default=0.0)
    print("  C: L1 %d children, L2 %d, most children of one parent %d, P's cap warning %s, P reaches x = %.4f" %
          (n1, n2, most, warn in l1["text"], reach))
    if most > C or warn not in l1["text"] or reach <= XF or not n1 < n0:
        fails.append("C: most children of one parent %d (cap %d), warning %s, P reaches %.4f, L1 %d / L0 %d children" %
                     (most, C, warn in l1["text"], reach, n1, n0))


RAMP = ("--gas-ramp", "2", "-0.05")
M = 2


def items(path):
    """The trajectory file's items: (key, the x of its first row), a parcel's piece one item, two pieces of one key
    two items (each restarting at image 0)."""
    out = []
    for z in datcols.parcel_zones(path, shared=True):
        key = (z["group"], z["id"], z["segment"])
        if out and out[-1][0] == key and z["image"] > out[-1][2]:
            out[-1] = (key, out[-1][1], z["image"])
        else:
            out.append((key, z["rows"][0]["X"], z["image"]))
    return out


def ramp(c, argv, fails):
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    r = copy.copy(c)
    r.sweeps = 5
    root = os.path.join(sr.TESTS, "mpi", "steady-rank-khrt", "OUTPUT", "steady-rank-khrt", "ramp")
    a = sr.leg(r, mpiexec, flag, drv, "held-n1", 2, 1, None, root)
    sr.ref_check(a, fails, "R ")
    b = sr.leg(r, mpiexec, flag, drv, "ramp-n2", 2, 2, "0,1", root, extra=RAMP)
    b2 = sr.leg(r, mpiexec, flag, drv, "ramp-n2-t2", 2, 2, "0,1", root, extra=RAMP, threads=2)
    for lg in (a, b, b2):
        if lg["rc"] != 0:
            fails.append("R %s: exit %s: %s" % (lg["tag"], lg["rc"], block_run.stop_line(lg["text"])))
            return
    sh = [int(x) for x in sr.SHARED.findall(b["text"])]
    sh2 = [int(x) for x in sr.SHARED.findall(b2["text"])]
    print("  R shared keys per sweep: %s (2 threads: %s)" % (sh, sh2))
    if len(sh) != r.sweeps or not any(sh[:M + r.K]) or any(sh[M + r.K:]):
        fails.append("R shared keys %r: one line per sweep, above 0 in a sweep up to %d, 0 after expected" %
                     (sh, M + r.K))
    if sh2 != sh:
        fails.append("R shared keys at 2 threads %r against %r" % (sh2, sh))
    for s in range(M + r.K + 1, r.sweeps + 1):
        bad, _, sa = sr.differing(a, b, s)
        print("  R sweep %d: %d of %d particle files differ from the 1-rank sweep on the held gas" %
              (s, len(bad), len(sa)))
        if bad:
            fails.append("R sweep %d: %r differ from the held 1-rank sweep" % (s, bad[:4]))
        sr.compare_tec(r, a, b, s, "R", fails)
    nthr, npair, nrank = 0, 0, 0
    for s in range(1, r.sweeps + 1):
        for f in sorted(sr.streams(b["dir"], s)):
            if not sr.same_bytes(os.path.join(b["dir"], "OUTPUT", f), os.path.join(b2["dir"], "OUTPUT", f)):
                nthr += 1
                fails.append("R sweep %d: %s differs between 1 and 2 threads per rank" % (s, f))
        it = items(os.path.join(b["dir"], "OUTPUT", "trajectories-A%s.dat" % sr.sweep_tag(s)))
        for (k1, x1, _), (k2, x2, _) in zip(it, it[1:]):
            if k1 != k2:
                continue
            npair += 1
            o1, o2 = int(x1 >= XF), int(x2 >= XF)
            if o1 != o2:
                nrank += 1
                if o1 > o2:
                    fails.append("R sweep %d: parcel %r of rank %d's block before rank %d's" % (s, k1, o1, o2))
    print("  R: %d particle files differ between 1 and 2 threads; %d pairs of trajectory items of one key, %d of "
          "them from two ranks, in rank order" % (nthr, npair, nrank))
    if not nrank:
        fails.append("R: no pair of trajectory items of one key from two ranks (non-vacuity)")


def euler(c, argv, fails):
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    e = copy.copy(c)
    e.name = c.name + "-euler"
    e.sweeps = 3
    e.eul_empty = False   # the inlet's 25 streams and their children fill every cell
    e.replace = tuple((o, n.replace("out-file    = S\n", "out-file    = E+S\n")) for o, n in c.replace)
    root = os.path.join(sr.TESTS, "mpi", c.folder, "OUTPUT", e.name)
    a = sr.leg(e, mpiexec, flag, drv, "b2-n1", 2, 1, None, root)
    sr.ref_check(a, fails, "E ")
    b = sr.leg(e, mpiexec, flag, drv, "b2-n2", 2, 2, "0,1", root)
    if a["rc"] != 0 or b["rc"] != 0:
        fails.append("E exit %s / %s: %s" % (a["rc"], b["rc"], block_run.stop_line(b["text"])))
        return
    own = []
    sr.compare(e, a, b, e.K, own)
    n = [len(sr.eul_files(a["dir"], s_)) for s_ in range(e.K + 1, e.sweeps + 1)]
    print("  E: Eulerian field files per compared sweep %s" % n)
    if n != [1] * (e.sweeps - e.K):
        own.append("Eulerian field files per compared sweep %r, one each expected" % n)
    fails.extend("E: " + f for f in own)


def cut(c, argv, fails):
    """X: 3 blocks cut at XC, every child born past the first rank face and the children ahead of their parents."""
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    e = copy.copy(c)
    e.name, e.blocks, e.owner, e.sweeps, e.K = c.name + "-cut", 3, "0,1,2", 4, 2
    e.gen, e.bounds = {3: GEN + ["--xfaces", "%r,%r" % XC]}, {3: list(XC)}
    e.add = "[IGLOO-Parameters]\ntime-end = %r\n" % TC
    root = os.path.join(sr.TESTS, "mpi", c.folder, "OUTPUT", e.name)
    a = sr.leg(e, mpiexec, flag, drv, "b3-n1", 3, 1, None, root)
    sr.ref_check(a, fails, "X ")
    b = sr.leg(e, mpiexec, flag, drv, "b3-n3", 3, 3, "0,1,2", root)
    if a["rc"] != 0 or b["rc"] != 0:
        fails.append("X exit %s / %s: %s" % (a["rc"], b["rc"], block_run.stop_line(b["text"])))
        return
    own = []
    sr.compare(e, a, b, e.K, own)
    hv = sr.handovers(e, a, 3, "0,1,2")
    mine = max(h - j for (h, j, _, _) in hv.values())
    nk = sum(1 for (h, j, _, _) in hv.values() if h == e.K and j >= 1)
    rows, cols = sr.joined(last_traj(a, e))
    ends = [(key[3] == 0, float(r[-1].split()[cols.index("X")])) for key, r in rows.items()]
    print("  X: %d paths, K = %d, at K with a parent's hand-over %d, the most hand-overs of one path's own %d; the "
          "parents' last x at most %.4f m, the children's at most %.4f m" %
          (len(hv), e.K, nk, mine, max(x for p_, x in ends if p_), max(x for p_, x in ends if not p_)))
    if not (nk > 0 and mine < e.K):
        own.append("K = %d reached by %d paths with a parent's hand-over, a path's own most %d: the leg tells a "
                   "child's inherited count from nothing" % (e.K, nk, mine))
    fails.extend("X: " + f for f in own)


def shed3(c, argv, fails):
    """S: a parent shedding on rank 0, rank 1 and rank 0 again (blocks cut at XA and XS, map 0,1,0)."""
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])

    def deck(name, xa):
        e = copy.copy(c)
        e.name, e.blocks, e.owner, e.sweeps, e.K = c.name + "-" + name, 3, "0,1,0", 4, 2
        e.gen, e.bounds = {3: GEN + ["--xfaces", "%r,%r" % (xa, XS)]}, {3: [xa, XS]}
        return e
    p = deck("shed-probe", XC[0])
    root = os.path.join(sr.TESTS, "mpi", c.folder, "OUTPUT", c.name + "-shed")
    l0 = sr.leg(p, mpiexec, flag, drv, "probe-n1", 3, 1, None, root)
    sr.ref_check(l0, fails, "S ")
    if l0["rc"] != 0:
        fails.append("S probe: exit %s: %s" % (l0["rc"], block_run.stop_line(l0["text"])))
        return
    kids, _ = births(last_traj(l0, p))
    best = None
    for pid, xs in sorted(kids.items()):
        xs = sorted(xs)
        if sum(1 for x in xs if x < XS) >= 4 and xs[-1] > XS and (best is None or xs[3] - xs[2] > best[1]):
            best = (pid, xs[3] - xs[2], 0.5 * (xs[2] + xs[3]))
    if best is None:
        fails.append("S probe: no parent with 4 children before x = %r and one beyond" % XS)
        return
    P, gap, xa = best
    print("  S probe: parent %d, its 3rd and 4th births %.3e m apart, XA = %.6f m" % (P, gap, xa))
    e = deck("shed", xa)
    a = sr.leg(e, mpiexec, flag, drv, "b3-n1", 3, 1, None, root)
    sr.ref_check(a, fails, "S ")
    b = sr.leg(e, mpiexec, flag, drv, "b3-n2", 3, 2, "0,1,0", root)
    if a["rc"] != 0 or b["rc"] != 0:
        fails.append("S exit %s / %s: %s" % (a["rc"], b["rc"], block_run.stop_line(b["text"])))
        return
    own = []
    sr.compare(e, a, b, e.K, own)
    xs = sorted(births(last_traj(a, e))[0].get(P, []))
    n1, n2 = sum(1 for x in xs if x < xa), sum(1 for x in xs if xa <= x < XS)
    n3 = len(xs) - n1 - n2
    print("  S: parent %d's children %d before XA, %d between XA and XS, %d beyond XS (1 rank)" % (P, n1, n2, n3))
    if not (n1 == 3 and n2 >= 1 and n3 >= 1):
        own.append("parent %d's children %d / %d / %d: 3, at least 1, at least 1 expected" % (P, n1, n2, n3))
    try:
        bad, _ = child_ids.check_zones(datcols.parcel_zones(last_traj(b, e)), N0)
    except ValueError as err:
        own.append("child IDs: %s" % err)
        bad = None
    if bad is not None:
        print("  S: 2-rank last sweep, %d children off the ID rule" % len(bad))
        if bad:
            own.append("child IDs off the rule, e.g. ID %d parent %d ordinal %d (rule %d)" % bad[0])
    fails.extend("S: " + f for f in own)


PARTS = {1: ("b2", "b4", "cap", "ramp", "euler", "cut", "shed"), 2: ("b2", "b4", "bin")}


def parse(args):
    """The driver's arguments without --ord2 and --part, the gas order, the part."""
    order = 2 if "--ord2" in args else 1
    args = [a for a in args if a != "--ord2"]
    i = args.index("--part") if "--part" in args else -1
    part = args[i + 1] if 0 <= i < len(args) - 1 else None
    if part not in PARTS[order]:
        raise SystemExit("[FAIL] check.py: --part %s: one of %s at gas order %d" % (part, PARTS[order], order))
    return args[:i] + args[i + 2:], order, part


if __name__ == "__main__":
    argv, order, part = parse(sys.argv[1:])
    c = case(order)
    if order == 2 and part in ("b2", "bin"):
        c.sweeps = 3
    if part in ("b2", "b4"):
        sr.run_case(c, argv, lambda legs, fails: ids(c, legs, fails), pairs=("own",) if part == "b2" else ("twin",))
        sys.exit(0)
    fails = []
    if part == "bin":
        sr.pair_legs(c, argv, fails, "B", formats=("binary",))
    else:
        {"cap": cap, "ramp": ramp, "euler": euler, "cut": cut, "shed": shed3}[part](c, argv, fails)
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] %s %s: every sweep from K + 1 on is the 1-rank sweep" % (c.name, part))

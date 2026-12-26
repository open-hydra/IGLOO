#!/usr/bin/env python3
"""mpi-steady-rank-khrt[-ord2]: steady block mode with KH-RT breakup, children shed on both sides of the rank face.

    check.py <mpiexec> <numproc-flag> <blocksweep> [--ord2]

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
   'hit the per-call shed cap (C)', P's path reaches x > XF, L1 has fewer children than L0."""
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


def case(order):
    return sr.Case("steady-rank-khrt" + ("-ord2" if order == 2 else ""), "breakup/khrt-e2e", 2, "0,1", order,
                   sweeps=5, K=1, K4=3, gen={2: ["--stretch", repr(STRETCH)] + GEN, 4: GEN}, bounds={2: [XF]},
                   replace=(("gas-order    = 1\n", "gas-order    = %d\nmollify      = off\n" % order),
                            ("out-file    = S\n", "out-file    = S\nplane-x     = 0.1\n")),
                   add="[IGLOO-Parameters]\ntime-end = 1.2e-3\n", folder="steady-rank-khrt")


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


def cap(c, legs, argv, fails):
    l0 = legs["b2-n1"]
    kids, n0 = births(last_traj(l0, c))
    cand = [(sum(1 for x in xs if x < XF), p) for p, xs in kids.items()
            if any(x < XF for x in xs) and any(x >= XF for x in xs)]
    if not cand:
        fails.append("C: no parent with children born on both sides of x = XF in L0")
        return
    C, P = min(cand)
    print("  C: parent %d, cap C = %d (its children before x = XF), L0 %d children" % (P, C, n0))
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    root = os.path.join(sr.TESTS, "mpi", c.folder, "OUTPUT", c.name)
    os.environ["IGLOO_TEST_MAX_SHED"] = str(C)
    try:
        l1 = sr.leg(c, mpiexec, flag, drv, "cap-n1", 2, 1, None, root)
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


if __name__ == "__main__":
    ord2 = "--ord2" in sys.argv
    argv = [a for a in sys.argv[1:] if a != "--ord2"]
    c = case(2 if ord2 else 1)

    def extra(legs, fails):
        ids(c, legs, fails)
        if not ord2:
            cap(c, legs, argv, fails)
    sr.run_case(c, argv, extra)

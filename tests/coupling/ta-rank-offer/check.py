#!/usr/bin/env python3
"""ta-rank-offer[-ord2]: time-accurate block mode, the step offer's reductions over the ranks: the runs of
tools/ta_rank.py (its docstring gives the rules; Henderson's drag, whose factor depends on the parcels' largest Re, Ma
and Tp/Tg, and Ranz-Marshall's heat), the offer and the largest drag time (TAU) of every step against one rank.
X  non-vacuity, 1-rank runs of the deck's parcels alone: the offer with all parcels is shorter than with the parcel
   that binds it alone (block 1; -ord2: the two of block 1's last cells' dual cells) and than with the fast hot parcel
   alone (block 2): the binding cell is rank 0's, its factor set by rank 1's parcel; the largest drag time is that
   parcel's (TAU with it alone equals TAU with all, and exceeds TAU without it); -ord2: the offer with the two is
   shorter than with rank 0's alone (rank 1's parcel raises the maximum of the binding cell's dual cell at the joint).
T  (order 1) POFF_T: a 0.15 um parcel at 1090 m/s in block 1 (rank 0: the largest Re and Ma, the binding cell) and
   the hot parcel at the gas velocity in block 2 (rank 1: the largest Tp/Tg), at 1 rank and at 2 (map 0,1), 10 steps
   of 1e-8 s (below the offer): every step's offer and TAU the 1-rank lines as text; non-vacuity: the 1-rank offer with the fast parcel alone differs
   (Henderson's factor reads the largest Tp/Tg, rank 1's).
Usage: check.py <mpiexec> <numproc-flag> <stepdrive> [--ord2]"""
import copy
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import ta_rank  # noqa: E402

ORD2 = "--ord2" in sys.argv
ARGV = [a for a in sys.argv if a != "--ord2"]
POFF_T = [(0.0313, 0.0237, 0.0262, 1090.0, 0.0, 0.0, 631.3, 1.5e-7, 100.0),
          (0.1137, 0.0263, 0.0237, 10.0, 0.0, 0.0, 15000.0, 2.0e-4, 100.0)]


def tr_leg(mpiexec, flag, drv, root, fails):
    c = ta_rank.named("ta-rank-offer")
    got = {}
    for tag, pop, n, owner in (("all", POFF_T, 1, None), ("fast", POFF_T[:1], 1, None), ("n2", POFF_T, 2, "0,1")):
        v = copy.copy(c)
        v.pop, v.dt = pop, 1.0e-8
        lg = ta_rank.leg(v, mpiexec, flag, drv, "T-" + tag, c.blocks, n, owner, root)
        st, tau = ta_rank.lines(lg["root"], "STEP"), ta_rank.lines(lg["root"], "TAU")
        if lg["rc"] != 0 or not st or not tau:
            fails.append("T %s: exit %s, %d STEP lines: %s" % (tag, lg["rc"], len(st), ta_rank.stop_line(lg["text"])))
            return
        got[tag] = ([r[3] for r in st], [r[1] for r in tau])
    a, f, b = float(got["all"][0][0]), float(got["fast"][0][0]), float(got["n2"][0][0])
    print("  T step 1 offer: all %.6e, the fast parcel alone %.6e (%.3f relative), 2 ranks %.6e; %d steps, the 2-rank "
          "offers and TAU %s" % (a, f, abs(f / a - 1.0), b, len(got["all"][0]),
                                 "the 1-rank lines" if got["n2"] == got["all"] else "DIFFER"))
    if got["n2"] != got["all"]:
        fails.append("T: the 2-rank offers / TAU %r differ from the 1-rank %r" % (got["n2"][0][:2] + got["n2"][1],
                                                                                 got["all"][0][:2] + got["all"][1]))
    if not f != a:
        fails.append("T: the offer with the fast parcel alone %r equals the offer with both" % f)


def extra(mpiexec, flag, drv, root, fails):
    alone(mpiexec, flag, drv, root, fails)
    if not ORD2:
        tr_leg(mpiexec, flag, drv, root, fails)


def alone(mpiexec, flag, drv, root, fails):
    c = ta_rank.named("ta-rank-offer" + ("-ord2" if ORD2 else ""))
    bind, fast = c.pop[:-1], c.pop[-1:]
    got = {}
    for tag, pop in (("all", c.pop), ("bind", bind), ("fast", fast)) + ((("p0", c.pop[:1]),) if ORD2 else ()):
        v = copy.copy(c)
        v.pop = pop
        lg = ta_rank.leg(v, mpiexec, flag, drv, "X-" + tag, c.blocks, 1, None, root)
        st, tau = ta_rank.lines(lg["root"], "STEP"), ta_rank.lines(lg["root"], "TAU")
        if lg["rc"] != 0 or not st or not tau:
            fails.append("X %s: exit %s, %d STEP lines: %s" % (tag, lg["rc"], len(st), ta_rank.stop_line(lg["text"])))
            return
        got[tag] = (float(st[0][3]), float(tau[-1][1]))
    print("  X step 1 offer / TAU: all %.6e / %.6e, binding parcel(s) alone %.6e / %.6e, fast parcel alone %.6e / %.6e"
          % (got["all"] + got["bind"] + got["fast"]))
    if not (got["all"][0] < got["bind"][0] and got["all"][0] < got["fast"][0]):
        fails.append("X: the offer with all parcels %r is not shorter than both alone (%r, %r)" %
                     (got["all"][0], got["bind"][0], got["fast"][0]))
    if not (got["fast"][1] == got["all"][1] and got["bind"][1] < got["all"][1]):
        fails.append("X: TAU all %r, fast alone %r, binding alone %r" % (got["all"][1], got["fast"][1], got["bind"][1]))
    if ORD2:
        print("  X step 1 offer: rank 0's parcel alone %.6e" % got["p0"][0])
        if not got["bind"][0] < got["p0"][0]:
            fails.append("X: the offer with both binding parcels %r is not shorter than with rank 0's alone %r" %
                         (got["bind"][0], got["p0"][0]))


ta_rank.run_case(ta_rank.named("ta-rank-offer" + ("-ord2" if ORD2 else "")), ARGV, extra=extra)

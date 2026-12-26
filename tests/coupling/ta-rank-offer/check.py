#!/usr/bin/env python3
"""ta-rank-offer[-ord2]: time-accurate block mode, the step offer's reductions over the ranks: the runs of
tools/ta_rank.py (its docstring gives the rules; Henderson's drag, whose factor depends on the parcels' largest Re, Ma
and Tp/Tg, and Ranz-Marshall's heat), the offer and the largest drag time (TAU) of every step against one rank.
X  non-vacuity, 1-rank runs of the deck's parcels alone: the offer with all parcels is shorter than with the parcel
   that binds it alone (block 1; -ord2: the two of block 1's last cells' dual cells) and than with the fast hot parcel
   alone (block 2): the binding cell is rank 0's, its factor set by rank 1's parcel; the largest drag time is that
   parcel's (TAU with it alone equals TAU with all, and exceeds TAU without it); -ord2: the offer with the two is
   shorter than with rank 0's alone (rank 1's parcel raises the maximum of the binding cell's dual cell at the joint).
Usage: check.py <mpiexec> <numproc-flag> <stepdrive> [--ord2]"""
import copy
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import ta_rank  # noqa: E402

ORD2 = "--ord2" in sys.argv
ARGV = [a for a in sys.argv if a != "--ord2"]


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


ta_rank.run_case(ta_rank.named("ta-rank-offer" + ("-ord2" if ORD2 else "")), ARGV, extra=alone)

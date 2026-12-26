#!/usr/bin/env python3
"""ta-rank-two-faces: time-accurate block mode, the runs of tools/ta_rank.py (its docstring gives the rules).
M  the 3-block deck at 3 ranks (map 0,1,2) against 1 rank by the same rules: the two parcels that pass both rank faces
   in a step end on rank 2, carried by the end-of-step hand-over (the witness counts at least 2 at step ends).
Usage: check.py <mpiexec> <numproc-flag> <stepdrive>"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import ta_rank  # noqa: E402


def three(mpiexec, flag, drv, root, fails):
    c = ta_rank.named("ta-rank-two-faces")
    a = ta_rank.leg(c, mpiexec, flag, drv, "m1", 3, 1, None, root)
    c.owner = [0, 1, 2]
    b = ta_rank.leg(c, mpiexec, flag, drv, "m3", 3, 3, "0,1,2", root)
    ta_rank.compare(c, a, b, fails)
    w = ta_rank.WITNESS.findall(b["text"])
    ev = int(w[-1][2]) if w else 0
    print("  M 3 ranks (map 0,1,2): %d hand-overs at step ends" % ev)
    if ev < 2:
        fails.append("M: %d hand-overs at step ends at 3 ranks, expected at least 2" % ev)


ta_rank.run_case(ta_rank.named("ta-rank-two-faces"), sys.argv, extra=three)

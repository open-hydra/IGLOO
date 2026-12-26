#!/usr/bin/env python3
"""ta-rank-101: time-accurate block mode, the runs of tools/ta_rank.py (its docstring gives the rules), and the
ballistic leg (ta_rank.ballistic: step-events-e1 at 2 ranks against the closed forms of free flight).
Crossings, each against one rank by the same rules:
F  the 4-block twin at 4 ranks, 3 stages a step, one parcel at 1000 m/s from x = 0.0123 m with the deck's parcels: its
   first step's three stages are rated on ranks 0, 1 and 2 (by the stage rule; with 2 stages it goes from rank 0 to
   rank 2 at the step's end);
N  the 2-block deck at 3 ranks, map 0,2: rank 1 owns no block;
E  the 2-block deck with a symmetry plane at y = 0 (`--sym-face 3`): a parcel 0.5 mm before the rank face and 0.4 mm
   above the plane at 10 m/s along x and -10 m/s along y meets the plane at the rank face's edge in its first step
   (x 0.0749 m), at 1 and 2 ranks; non-vacuity: its exit-free path keeps it in flight and the 2-rank run hands it over.
Usage: check.py <mpiexec> <numproc-flag> <stepdrive>"""
import copy
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import ta_rank  # noqa: E402

FAST = (0.0123, 0.0288, 0.0213, 1000.0, 0.0, 0.0, 600.0, 2.0e-5, 100.0)
EDGE = (0.0745, 0.0004, 0.0262, 10.0, -10.0, 0.0, 600.0, 2.0e-5, 100.0)


def crossings(mpiexec, flag, drv, root, fails):
    ta_rank.ballistic(mpiexec, flag, drv, root, fails)
    base = ta_rank.named("ta-rank-101")
    f = copy.copy(base)
    f.name, f.pop, f.stages = "F", base.pop + [FAST], 3
    a = ta_rank.leg(f, mpiexec, flag, drv, "F1", 4, 1, None, root)
    f.owner = [0, 1, 2, 3]
    b = ta_rank.leg(f, mpiexec, flag, drv, "F4", 4, 4, "0,1,2,3", root)
    ta_rank.compare(f, a, b, fails)
    n = copy.copy(base)
    n.name = "N"
    a = ta_rank.leg(n, mpiexec, flag, drv, "N1", 2, 1, None, root)
    n.owner = [0, 2]
    b = ta_rank.leg(n, mpiexec, flag, drv, "N3", 2, 3, "0,2", root)
    ta_rank.compare(n, a, b, fails)
    e = copy.copy(base)
    e.name, e.pop, e.gen, e.witness = "E", [EDGE], base.gen + ["--sym-face", "3"], True
    a = ta_rank.leg(e, mpiexec, flag, drv, "E1", 2, 1, None, root)
    b = ta_rank.leg(e, mpiexec, flag, drv, "E2", 2, 2, "0,1", root)
    ta_rank.compare(e, a, b, fails)


ta_rank.run_case(ta_rank.named("ta-rank-101"), sys.argv, extra=crossings)

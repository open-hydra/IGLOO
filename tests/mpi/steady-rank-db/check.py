#!/usr/bin/env python3
"""mpi-steady-rank-db[-ord2]: steady block mode with database streams whose points lie in both blocks.

    check.py <mpiexec> <numproc-flag> <blocksweep> [--ord2]

Deck: tools/make_box_case.py --blocks 2 --no-inlet --gradient 1000 (the 4-block twin --blocks 4; a 10 m/s gas, 600 K
at x = 0 and 1000 K/m along x), infrastructure/db-injection's input.ini (Stokes drag, a row per cell crossed,
`print-dcell = 1`) with the dimensionless columns in the rows (`traj-variables = mech thermo adim`: the receiver writes
the row of the cell a parcel enters at its hand-over, whose columns read, at gas order 2, the sample of the sender's
last right-hand side) and four database points: x = 0.0137 and 0.0363 m (block 1), 0.0863 and 0.1037 m (block 2;
blocks 3 of the twin), the last two with temp0 = 0 and up = 1e30 (the gas temperature and velocity at the point,
injectionGasState: on a rank that does not hold the point's gas their speed is 0, so a stream's terms taken on every
rank double the rate sum but not the mean speed, and move the scatter quantum line), a plane at x = 0.1 m,
`[IGLOO-Parameters] time-end = 0.012` s, `mollify = off`; --ord2: gas order 2.
A database stream is pinned on rank 0 (iInj = 0): a point in another rank's block is handed at time 0 (one sweep),
then each rank face once more: K = 1 on the 2-block deck, K = 3 on the twin (block-1 points: three faces; block-3
points: the time-0 hand-over and one face). Legs and comparisons: tools/steady_rank.py.
T  time 0: every leg's last injection file holds each database parcel's row once (IDs 1-4).
S  (gas order 1) the scatter accumulator across a changing quantum: the 2-block deck with `--gas-ramp 2 -0.2` (U times
   0.6 and 0.8 in sweeps 1 and 2; the two gas-velocity streams set the mean injection speed, so the quantum falls
   from sweep to sweep) and `fsample-traj = 5000`, against a 1-rank run on the same ramp: in sweeps 1 to 3 each
   parcel's scatter rows before x = 0.075 m are the 1-rank run's (tools/steady_rank.py, scatter_ramp).
B  --ord2: the legs again with binary particle files, from sweep K + 1 on each the 1-rank file byte for byte (the text
   files print the dimensionless columns to 7 digits; the receiver's own sample at the crossing, which the hand-over
   replaces by the sender's, differs from it by about one unit in the last place).
T0 (gas order 1) the twin with the block-3 points only (x = 0.0863 and 0.1037 m), at 1 and 4 ranks: each is handed
   at time 0, then at the face x = 0.1125 m, K = 2 by the rule; the legs by the rules, the hand-over line's most of
   one parcel 2 (the time-0 hand-over counted)."""
import copy
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402
import steady_rank as sr  # noqa: E402


def case(order):
    rep = (("gas-order    = 1\n", "gas-order    = %d\nmollify      = off\n" % order),
           ("x     = 0.01 0.01 0.01 0.01 0.01\n", "x     = 0.0137 0.0363 0.0863 0.1037\n"),
           ("y     = 0.005 0.015 0.025 0.035 0.045\n", "y     = 0.0137 0.0263 0.0337 0.0163\n"),
           ("z     = 0.025\n", "z     = 0.0237\n"),
           ("temp0 = 300.0\n", "temp0 = 300.0 300.0 0.0 0.0\n"),
           ("up    = 1.0\n", "up    = 1.0 1.0 1.0e30 1.0e30\n"),
           ("out-file    = S\n", "out-file    = S\nplane-x     = 0.1\ntraj-variables = mech thermo adim\n"))
    return sr.Case("steady-rank-db" + ("-ord2" if order == 2 else ""), "infrastructure/db-injection", 2, "0,1", order,
                   sweeps=4, K=1, K4=3, gen=["--no-inlet", "--gradient", "1000"], replace=rep,
                   add="[IGLOO-Parameters]\ntime-end = 0.012\n",
                   folder="steady-rank-db")


def time0_only(c, argv, fails):
    """The twin with the two points of block 3 only, at 1 and 4 ranks: handed at time 0, then at one face."""
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    e = copy.copy(c)
    e.name = c.name + "-t0"
    new = {"x     =": "x     = 0.0863 0.1037\n", "y     =": "y     = 0.0337 0.0163\n",
           "temp0 =": "temp0 = 0.0 0.0\n", "up    =": "up    = 1.0e30 1.0e30\n"}
    e.replace = tuple((o, new.get(o[:7], n)) for o, n in c.replace)
    root = os.path.join(sr.TESTS, "mpi", c.folder, "OUTPUT", e.name)
    a = sr.leg(e, mpiexec, flag, drv, "b4-n1", 4, 1, None, root)
    b = sr.leg(e, mpiexec, flag, drv, "b4-n4", 4, 4, "0,1,2,3", root)
    if a["rc"] != 0 or b["rc"] != 0:
        fails.append("T0 exit %s / %s: %s" % (a["rc"], b["rc"], block_run.stop_line(b["text"])))
        return
    own = []
    sr.compare(e, a, b, 2, own)
    fails.extend("T0: " + f for f in own)


def time0(c, legs, fails):
    for tag, lg in sorted(legs.items()):
        f = os.path.join(lg["dir"], "OUTPUT", "injection-A%s.dat" % sr.sweep_tag(c.sweeps))
        ids = sorted(sr.ids_of(f)) if os.path.isfile(f) else None
        print("  T %s: injection rows of IDs %s" % (tag, ids))
        if ids != [1, 2, 3, 4]:
            fails.append("T %s: the injection file holds IDs %s, expected each of 1-4 once" % (tag, ids))


if __name__ == "__main__":
    ord2 = "--ord2" in sys.argv
    argv = [a for a in sys.argv[1:] if a != "--ord2"]
    c = case(2 if ord2 else 1)

    def extra(legs, fails):
        time0(c, legs, fails)
        if ord2:
            sr.binary_legs(c, argv, fails)
        else:
            sr.scatter_ramp(c, argv, fails, 0.075, -0.2)
            time0_only(c, argv, fails)
    sr.run_case(c, argv, extra)

#!/usr/bin/env python3
"""mpi-steady-rank-wedge: steady block mode on an axisymmetric wedge whose two blocks meet at a 101 face (x = 0.8 m),
gas order 2, the parcels folding sectors after the face.

    check.py <mpiexec> <numproc-flag> <blocksweep>

Deck: infrastructure/swirl-wedge-2blk-ord2-dual's INPUT/ and input.ini with `out-file = S` (three database parcels
from x = 0.105 m, a solid-body swirl); `blocksweep --gas INPUT/solfile.tec --deposits --sweeps 2` at 1 rank and at 2
ranks (map 0,1). K = 1: sweep 2 by the conv rules (tools/steady_rank.py), sweep 1 by the hand-over rule.
F  non-vacuity, on every leg's sweep-2 trajectories: a parcel with a row beyond x = 0.8 m and, after it, a row pair
   whose azimuth atan2(z, y) changes by more than half the wedge's angle (1 degree): a sector fold after the face.
B  the legs again in text and with binary particle files (tools/steady_rank.py, pair_legs).
E  the Eulerian moments on from the first sweep (`out-file = E+S`): the legs by the same rules, the Eulerian field of
   sweep 2 per cell and variable against the 1-rank one (steady_rank.compare_eul, the Eulerian tally's bound, through
   the vertex-class merge at the 101 face and the octant average of gas order 2)."""
import copy
import math
import os
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402
import steady_rank as sr  # noqa: E402

SRC = os.path.join(sr.TESTS, "infrastructure", "swirl-wedge-2blk-ord2-dual")
XF, DELTA = 0.8, math.radians(1.0)


def mk(dd, blocks):
    os.makedirs(os.path.join(dd, "INPUT"))
    for f in ("bc.txt", "solfile.tec", "phase.txt", "properties.dat"):
        shutil.copy(os.path.join(SRC, "INPUT", f), os.path.join(dd, "INPUT", f))


def folds(lg):
    rows, cols = sr.joined(os.path.join(lg["dir"], "OUTPUT", "trajectories-A%s.dat" % sr.sweep_tag(2)))
    ix, iy, iz = cols.index("X"), cols.index("Y"), cols.index("Z")
    n = 0
    for key, rs in rows.items():
        v = [[float(w) for w in r.split()] for r in rs]
        past = [i for i, r in enumerate(v) if r[ix] > XF]
        if past and any(abs(math.atan2(b[iz], b[iy]) - math.atan2(a[iz], a[iy])) > DELTA / 2
                        for a, b in zip(v[past[0]:], v[past[0] + 1:])):
            n += 1
    return n, len(rows)


def euler_legs(c, mpiexec, flag, drv, fails):
    e = copy.copy(c)
    e.name = "steady-rank-wedge-euler"
    e.replace = (("out-file    = ALL\n", "out-file    = E+S\n"),)
    root = os.path.join(sr.TESTS, "mpi", "steady-rank-wedge", "OUTPUT", e.name)
    a = sr.leg(e, mpiexec, flag, drv, "n1", 2, 1, None, root)
    b = sr.leg(e, mpiexec, flag, drv, "n2", 2, 2, "0,1", root)
    if a["rc"] != 0 or b["rc"] != 0:
        fails.append("E exit %s / %s: %s" % (a["rc"], b["rc"], block_run.stop_line(b["text"])))
        return
    own = []
    sr.compare(e, a, b, e.K, own)
    n = len(sr.eul_files(a["dir"], e.K + 1))
    print("  E: %d Eulerian field file(s) in sweep %d, compared by the rules" % (n, e.K + 1))
    if n != 1:
        own.append("%d Eulerian field files in sweep %d, 1 expected" % (n, e.K + 1))
    fails.extend("E: " + f for f in own)


def main():
    mpiexec, flag, drv = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    c = sr.Case("steady-rank-wedge", "infrastructure/swirl-wedge-2blk-ord2-dual", 2, "0,1", 2, sweeps=2, K=1, K4=None,
                replace=(("out-file    = ALL\n", "out-file    = S\n"),), lx=2.0, bounds=[XF], make=mk)
    root = os.path.join(sr.TESTS, "mpi", "steady-rank-wedge", "OUTPUT")
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root)
    fails = []
    a = sr.leg(c, mpiexec, flag, drv, "n1", 2, 1, None, root)
    b = sr.leg(c, mpiexec, flag, drv, "n2", 2, 2, "0,1", root)
    for lg, n in ((a, 1), (b, 2)):
        print("  leg %s: exit %s, witness %s" % (lg["tag"], lg["rc"], block_run.witness(lg["text"], n)))
        if lg["rc"] != 0 or not block_run.witness(lg["text"], n):
            fails.append("leg %s: exit %s: %s" % (lg["tag"], lg["rc"], block_run.stop_line(lg["text"])))
    if not fails:
        sr.compare(c, a, b, c.K, fails)
        for lg in (a, b):
            n, tot = folds(lg)
            print("  F %s: %d of %d parcels fold a sector after the face" % (lg["tag"], n, tot))
            if not n:
                fails.append("F %s: no parcel folds a sector after the face" % lg["tag"])
        sr.pair_legs(c, [mpiexec, flag, drv], fails, "B")
        euler_legs(c, mpiexec, flag, drv, fails)
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] steady-rank-wedge: sweep 2 at 2 ranks is the 1-rank sweep")


if __name__ == "__main__":
    main()

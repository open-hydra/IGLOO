#!/usr/bin/env python3
"""mpi-steady-rank-residue: steady block mode with burnout residues continued across a rank face.

    check.py <mpiexec> <numproc-flag> <blocksweep>

Deck: combustion/burn-box-residue (25 aluminium parcels in a uniform 10 m/s box; at burnout, x = 72.247 mm, each
leaves a residue of its alumina cap, born undercooled: it freezes, then relaxes) on tools/make_box_case.py --blocks 2
--kv 1.0 --kt 1.0 --rp 15e-6, the rank face placed by --stretch R (the 4-block twin unstretched: faces at 37.5, 75
and 112.5 mm); 5 sweeps, K = 1 (K = 3 on the twin). The residue's model reads its diameter, mass and heat capacity
from the auxiliary array integrate packs at the parcel's first entry, while the parcel's own diameter is recomputed
after every segment (it can differ from the birth value in the last bit): the rank that continues a residue takes
the stopping rank's array.
F  the face after the burnout point, R = 1.0, 1.02, 1.04, 1.06 (75.0, 74.3, 73.5, 72.8 mm): the residues cross it.
   The standard legs at R = 1.0 (tools/steady_rank.py); at each R the 2-block legs, from sweep 2 on every particle
   file the 1-rank sweep's, in text and with binary particle files byte for byte.
P  the face before it, R = 1.08, 1.1 (72.1, 71.4 mm): the parents cross it and burn out on rank 1; the same legs."""
import copy
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import make_box_case as mbc  # noqa: E402
import steady_rank as sr  # noqa: E402

GEN = ["--kv", "1.0", "--kt", "1.0", "--rp", "15e-6"]
AFTER = (1.0, 1.02, 1.04, 1.06)
BEFORE = (1.08, 1.1)


def case(R):
    xf = mbc.node_x(mbc.NX // 2, mbc.NX, R, mbc.LX / mbc.NX)
    name = "steady-rank-residue" + ("" if R == 1.0 else "-R%s" % R)
    return sr.Case(name, "combustion/burn-box-residue", 2, "0,1", 1, sweeps=5, K=1, K4=3,
                   gen={2: GEN + (["--stretch", repr(R)] if R != 1.0 else []), 4: GEN}, bounds={2: [xf]},
                   folder="steady-rank-residue"), xf


def two_block(R, argv, fails):
    """The 2-block legs at R, text and binary, from sweep K + 1 on the 1-rank sweep's."""
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    c, xf = case(R)
    print("  R = %s, the rank face at x = %.6f m:" % (R, xf))
    own = []
    for fmt in ("text", "binary"):
        cc = copy.copy(c)
        if fmt == "binary":
            cc.name = c.name + "-bin"
            cc.replace = c.replace + (("[IGLOO-IO]\n", "[IGLOO-IO]\nparticle-format = binary\n"),)
        root = os.path.join(sr.TESTS, "mpi", c.folder, "OUTPUT", cc.name)
        a = sr.leg(cc, mpiexec, flag, drv, "b2-n1", 2, 1, None, root)
        b = sr.leg(cc, mpiexec, flag, drv, "b2-n2", 2, 2, "0,1", root)
        if a["rc"] != 0 or b["rc"] != 0:
            own.append("%s exit %s / %s" % (fmt, a["rc"], b["rc"]))
            continue
        if fmt == "text":
            sr.compare(cc, a, b, c.K, own)
            continue
        for s in range(c.K + 1, c.sweeps + 1):
            bad, _, sa = sr.differing(a, b, s)
            nbin = sum(1 for f in sa if f.endswith(".bin"))
            print("  B sweep %d: %d binary particle files, %d differ %s" % (s, nbin, len(bad), bad[:4]))
            if bad or nbin < 4:
                own.append("B sweep %d: %d binary files, %r differ" % (s, nbin, bad[:4]))
    fails.extend("R = %s: %s" % (R, f) for f in own)


if __name__ == "__main__":
    argv = sys.argv[1:]
    c0 = case(1.0)[0]

    def extra(legs, fails):
        sr.binary_legs(c0, argv, fails)
        for R in AFTER[1:] + BEFORE:
            two_block(R, argv, fails)
    sr.run_case(c0, argv, extra)

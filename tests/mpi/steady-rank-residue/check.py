#!/usr/bin/env python3
"""mpi-steady-rank-residue: steady block mode with burnout residues continued across a rank face.

    check.py <mpiexec> <numproc-flag> <blocksweep> --part <part>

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
P  the face before it, R = 1.08, 1.1 (72.1, 71.4 mm): the parents cross it and burn out on rank 1; the same legs
   without the hand-over rule (a parent's last row lies on the rank face, its burnout past it writes none).
N  the face inside the parent's last solver step before burnout, R = 1.0762280196660314 and 1.0762258643068745
   (72.24640 and 72.24648 mm; the step runs from 72.24633 to 72.24652 mm at R = 1.0): the step that crosses the
   face burns the parent out, which ends on the face, and its residue is born in the cell past it, rank 1's block:
   rank 0 hands it over before its first step (no residue in rank 0's sweep 1); the same legs without the hand-over
   rule (the parent's last row lies on the face) and with no segment zone (a newborn handed before its first row
   starts its zone on the receiver); the hand-over line 25 x 5 = 125 (each residue handed once per sweep).
Parts, one ctest entry each: r1 (R = 1.0: the standard and the binary legs), after (F's other faces), before (P),
inside (N). A 1-rank leg runs 2 sweeps (sweep 2 the bytes of sweep 1, asserted) and stands for the later ones."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import make_box_case as mbc  # noqa: E402
import steady_rank as sr  # noqa: E402

GEN = ["--kv", "1.0", "--kt", "1.0", "--rp", "15e-6"]
AFTER = (1.0, 1.02, 1.04, 1.06)
BEFORE = (1.08, 1.1)
INSIDE = (1.0762280196660314, 1.0762258643068745)


def case(R):
    xf = mbc.node_x(mbc.NX // 2, mbc.NX, R, mbc.LX / mbc.NX)
    name = "steady-rank-residue" + ("" if R == 1.0 else "-R%s" % R)
    return sr.Case(name, "combustion/burn-box-residue", 2, "0,1", 1, sweeps=5, K=1, K4=3,
                   gen={2: GEN + (["--stretch", repr(R)] if R != 1.0 else []), 4: GEN}, bounds={2: [xf]},
                   folder="steady-rank-residue", parents={"OX": "A"}, ref_sweeps=2), xf


def two_block(R, argv, fails):
    c, xf = case(R)
    c.k_rule = R not in BEFORE + INSIDE
    c.need_segments = R not in INSIDE
    if R in INSIDE:
        c.handed = 25 * c.sweeps
    print("  R = %s, the rank face at x = %.6f m:" % (R, xf))
    sr.pair_legs(c, argv, fails, "R = %s" % R)


def newborn(R, argv, fails):
    """N: the residues of the 2-rank leg's sweep 1 (rank 0's file): none; in the 1-rank run they start on the face."""
    c, xf = case(R)
    root = os.path.join(sr.TESTS, "mpi", c.folder, "OUTPUT", c.name)
    for tag, want in (("b2-n2", 0), ("b2-n1", 25)):
        p = os.path.join(root, tag, "OUTPUT", "trajectories-OX.dat")
        n = sum(1 for ln in open(p) if ln.lstrip().upper().startswith("ZONE")) if os.path.isfile(p) else -1
        print("  N R = %s %s: %d residue zones in sweep 1" % (R, tag, n))
        if n != want:
            fails.append("N R = %s %s: %d residue zones in sweep 1, expected %d" % (R, tag, n, want))


PARTS = ("r1", "after", "before", "inside")

if __name__ == "__main__":
    args = sys.argv[1:]
    i = args.index("--part") if "--part" in args else -1
    part = args[i + 1] if 0 <= i < len(args) - 1 else None
    if part not in PARTS:
        raise SystemExit("[FAIL] check.py: --part %s: one of %s" % (part, PARTS))
    argv = args[:i] + args[i + 2:]
    if part == "r1":
        c0 = case(1.0)[0]
        sr.run_case(c0, argv, lambda legs, fails: sr.binary_legs(c0, argv, fails))
        sys.exit(0)
    fails = []
    for R in {"after": AFTER[1:], "before": BEFORE, "inside": INSIDE}[part]:
        two_block(R, argv, fails)
    if part == "inside":
        for R in INSIDE:
            newborn(R, argv, fails)
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] steady-rank-residue %s: every sweep from K + 1 on is the 1-rank sweep" % part)

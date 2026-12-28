#!/usr/bin/env python3
"""mpi-steady-rank-injmove: a pinned parcel whose injection point lies in another rank's block, handed at time 0.

    check.py <mpiexec> <numproc-flag> <blocksweep>

Deck: steady-rank-101's at gas order 1 (tests/mpi/steady-rank-101/check.py), driven by `blocksweep --shift-inj 13
0.0753425`: parcel 13 (the centre inlet cell's of the 25) keeps its pin cell, block 1's inlet cell (1, 3, 3), and
its injection point moves to x = Lx/2 + 0.137 dx = 0.0753425 m, inside block 2 (block 3 on the 4-block twin), its y
and z kept. The pin cell does not hold the point: the cell search gives it to block 2's cell, and in block mode the
rank of block 1 sets it up and hands it at time 0. K = 1 on the 2-block deck (parcel 13 handed at time 0, the others
at the face), K = 3 on the twin (the other parcels cross three faces).
I  the pin first (`blocksweep --dump-pin` at 1 rank): parcel 13's pin is block 1's cell (1, 3, 3) at y = z =
   0.025 m; another layout stops the check.
Legs and comparisons: tools/steady_rank.py (1 and 2 ranks, the twin at 1 and 4), sweeps 2 to 4 (5 on the twin)
against the 1-rank sweeps. Non-vacuity, on every leg: the log holds ' [IGLOO] 1 parcel(s) whose injection point lies
outside its injection cell: given to the cell that holds it', and the 1-rank sweep's injection file holds parcel 13's
row at x = 0.0753425 m."""
import os
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import block_run  # noqa: E402
import datcols  # noqa: E402
import steady_rank as sr  # noqa: E402

MOVED = " [IGLOO] 1 parcel(s) whose injection point lies outside its injection cell: given to the cell that holds it"
X13 = 0.0753425


def case():
    return sr.Case("steady-rank-injmove", "standard/drag-stokes", 2, "0,1", 1, sweeps=5, K=1, K4=3,
                   replace=(("gas-order    = 1\n", "gas-order    = 1\nmollify      = off\n"),
                            ("out-file    = S\n", "out-file    = S\nplane-x     = 0.1\n")),
                   add="[IGLOO-Parameters]\ntime-end = 0.014\n", drv_args=["--shift-inj", "13", repr(X13)])


def hexd(h):
    return struct.unpack(">d", bytes.fromhex(h))[0]


def pin(argv, fails):
    c = case()
    dd = os.path.join(HERE, "OUTPUT", "pin")
    sr.make_deck(dd, c, 2)
    rc, text = block_run.launch(argv[0], argv[1], 0, [os.path.abspath(argv[2]), "--dump-pin"], dd, "run",
                                timeout=sr.TIMEOUT)
    rows = [ln.split() for ln in open(os.path.join(dd, "OUTPUT", "pin-dump.rank0.txt"))] if rc == 0 else []
    p13 = [r for r in rows if r and r[0] == "13"]
    ok = len(p13) == 1 and [int(x) for x in p13[0][1:5]] == [1, 1, 3, 3] and \
        abs(hexd(p13[0][6]) - 0.025) < 1e-12 and abs(hexd(p13[0][7]) - 0.025) < 1e-12
    print("  I pin: exit %s, parcel 13 %s" % (rc, p13[0][:5] if p13 else "absent"))
    if not ok:
        fails.append("I pin: parcel 13's pin is not block 1's cell (1, 3, 3) at y = z = 0.025 m: %s" % p13[:1])
    return ok


def extra(legs, fails):
    for tag, lg in sorted(legs.items()):
        n = lg["text"].count(MOVED)
        inj = os.path.join(lg["dir"], "OUTPUT", "injection-A.dat")
        x13 = None
        if lg["nranks"] == 1 and os.path.isfile(inj):
            cols = None
            for line in open(inj):
                w = line.split()
                if not w:
                    continue
                if w[0].lower().startswith("variables"):
                    cols = datcols._names(line) if '"' in line else None
                elif w[0][0] in "-0123456789." and cols and len(w) == len(cols) and int(float(w[cols.index("ID")])) == 13:
                    x13 = float(w[cols.index("X")])
        print("  %s: the moved-point line %d times%s" % (tag, n, "" if lg["nranks"] > 1 else
                                                          ", parcel 13's injection row at x = %r" % x13))
        if n < 1:
            fails.append("%s: no moved-point line" % tag)
        if lg["nranks"] == 1 and (x13 is None or abs(x13 - X13) > 1e-6):
            fails.append("%s: parcel 13's injection row at x = %r, expected %r" % (tag, x13, X13))


if __name__ == "__main__":
    fails0 = []
    if not pin(sys.argv[1:], fails0):
        for f in fails0:
            print("[FAIL] " + f)
        sys.exit(1)
    sr.run_case(case(), sys.argv[1:], extra)

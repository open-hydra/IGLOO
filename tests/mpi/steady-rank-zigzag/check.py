#!/usr/bin/env python3
"""mpi-steady-rank-zigzag[-ord2]: steady block mode on a channel of 3 blocks whose owners alternate (map 0,1,0).

    check.py <mpiexec> <numproc-flag> <blocksweep> [--ord2]

Deck: steady-rank-101's (tests/mpi/steady-rank-101/check.py) on tools/make_box_case.py --blocks 3 (rank faces at
x = 0.05 and 0.1 m): every parcel goes from rank 0 to rank 1 and back, K = 2; the 4-block twin (map 0,1,2,3) K = 3.
--ord2: gas order 2 with the default mollifier (8 passes): the source field is not compared per cell; instead
`blocksweep --source-ranks` after each solve compares every rank's sources with rank 0's, bit for bit.
S  (--ord2) every leg's ` [blocksweep] sweep <s> sources on every rank: <n> values, <d> differ` lines: one per sweep,
   n > 0, d = 0.
Legs and the other comparisons: tools/steady_rank.py."""
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import steady_rank as sr  # noqa: E402

SRC = re.compile(r"\[blocksweep\] sweep (\d+) sources on every rank: (\d+) values, (-?\d+) differ")


def case(order):
    if order == 1:
        rep = (("gas-order    = 1\n", "gas-order    = 1\nmollify      = off\n"),
               ("out-file    = S\n", "out-file    = S\nplane-x     = 0.1\n"))
    else:
        rep = (("gas-order    = 1\n", "gas-order    = 2\n"), ("out-file    = S\n", "out-file    = S\nplane-x     = 0.1\n"))
    return sr.Case("steady-rank-zigzag" + ("-ord2" if order == 2 else ""), "standard/drag-stokes", 3, "0,1,0", order,
                   sweeps=5, K=2, K4=3, replace=rep, add="[IGLOO-Parameters]\ntime-end = 0.014\n",
                   folder="steady-rank-zigzag", mollify=order == 2,
                   drv_args=["--source-ranks"] if order == 2 else [])


def source_ranks(legs, fails):
    for tag, lg in sorted(legs.items()):
        got = SRC.findall(lg["text"])
        print("  S %s: %d source lines, values %s, differing %s" % (tag, len(got), sorted({int(n) for _, n, _ in got}),
                                                                   sorted({int(d) for _, _, d in got})))
        if len(got) != 5 or any(int(n) <= 0 or int(d) != 0 for _, n, d in got):
            fails.append("S %s: source lines %r" % (tag, got[:5]))


if __name__ == "__main__":
    ord2 = "--ord2" in sys.argv
    argv = [a for a in sys.argv[1:] if a != "--ord2"]
    sr.run_case(case(2 if ord2 else 1), argv, source_ranks if ord2 else None)

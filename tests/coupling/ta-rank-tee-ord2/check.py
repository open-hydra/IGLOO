#!/usr/bin/env python3
"""ta-rank-tee-ord2: time-accurate block mode at gas order 2 on a face met by two blocks of other ranks, the runs and
rules of tools/ta_rank.py (its docstring gives them).

    check.py <mpiexec> <numproc-flag> <stepdrive>

Deck: tools/block_run.lattice_deck's tee (block 1, 4 x 8 x 4 cells of 0.01 m, has blocks 2 (rows 1-3) and 3 (rows
4-8) behind its face 2; 2 and 3 meet at y = 0.03 m), its gas different in every cell, gas order 2, Stokes drag and
heat; six parcels of 20 um at 400 K, across 1|2, 1|3, 2|3 and 3|2, one through 1|2 then 2|3, one from 2 back to 1.
Every leg `stepdrive --poison --gas-stage 0.01 run 2 1e-4 20`: the gas of the blocks another rank owns 1e30, the
x-velocity of every owned cell scaled by 1 + 0.01 k at the k-th stage of the run (the gas differs between the two
stages of a step and between steps). Legs: 1 rank, 3 ranks (map 0,1,2), 2 ranks (map 0,1,1), each multi-rank leg
against the 1-rank leg by ta_rank.compare (pop, books, offer, src, witness, order, the non-vacuity on each rank
face)."""
import os
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402
import ta_rank  # noqa: E402

POP = [(0.0352, 0.0263, 0.0213, 10.0, 4.0, 0.0, 400.0, 2.0e-5, 100.0),
       (0.0318, 0.0512, 0.0137, 10.0, -3.0, 0.0, 400.0, 2.0e-5, 100.0),
       (0.0333, 0.0137, 0.0288, 10.0, 0.0, 0.0, 400.0, 2.0e-5, 100.0),
       (0.0452, 0.0283, 0.0312, 5.0, 5.0, 0.0, 400.0, 2.0e-5, 100.0),
       (0.0513, 0.0327, 0.0113, 0.0, -6.0, 0.0, 400.0, 2.0e-5, 100.0),
       (0.0437, 0.0163, 0.0237, -10.0, 0.0, 0.0, 400.0, 2.0e-5, 100.0)]


def tee_block(row):
    return 1 if row[0] < 0.04 else (2 if row[1] < 0.03 else 3)


def main():
    mpiexec, flag, drv = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    root = os.path.join(os.getcwd(), "OUTPUT")
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root)
    case = ta_rank.Case("ta-rank-tee-ord2", 3, [0, 1, 2], 2, POP, 1.0e-4, 20,
                        make=lambda dd: block_run.lattice_deck(dd, "", block_run.TEE), start=tee_block,
                        faces=[(1, 2), (1, 3), (2, 3)], drv_args=["--poison", "--gas-stage", "0.01"])
    fails = []
    a = ta_rank.leg(case, mpiexec, flag, drv, "n1", 3, 1, None, root)
    for n, owner in ((3, "0,1,2"), (2, "0,1,1")):
        b = ta_rank.leg(case, mpiexec, flag, drv, "n%d-%s" % (n, owner.replace(",", "")), 3, n, owner, root)
        ta_rank.compare(case, a, b, fails)
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] ta-rank-tee-ord2: 1 vs 3 ranks (one block each) and vs 2 ranks, the gas changed at every stage")


if __name__ == "__main__":
    main()

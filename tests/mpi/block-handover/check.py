#!/usr/bin/env python3
"""mpi-handover: the packet exchange of block mode, deck-free (blocksweep --handover-selftest).

    check.py <mpiexec> <numproc-flag> <blocksweep>

At P = 3 and P = 4 ranks x 1 thread: rank r sends rank mod(r + k, P) a FULL packet of parcel 100 r + k (k = 0..P-1)
and rank mod(r + 1, P) three more, of the IDs 1, 0x7FF0000000000001 and 0x7FF8000000000001; every rank must receive
its packets bit for bit in source-rank order, and the three IDs' bits broadcast as doubles. A second round on the
same outbox: every rank but the last sends rank d a packet of parcel 1000 + 10 r + d with r + d + 1 state words (the
packets of unequal lengths), the last rank sends nothing; every rank must receive P - 1 packets bit for bit.
  H1  each run exits 0 and prints the driver's witness 'MPI ranks = P'
  H2  each of the P ranks prints its [PASS] line (a rank that receives a packet out of place, short or overwritten
      prints [FAIL] and aborts the run), with P - 1 packets in round 2"""
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    mpiexec, flag, exe = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    fails = []
    for p in (3, 4):
        dd = os.path.join(HERE, "OUTPUT", "n%d" % p)
        shutil.rmtree(dd, ignore_errors=True)
        os.makedirs(dd)
        rc, text = block_run.launch(mpiexec, flag, p, [exe, "--handover-selftest"], dd, "run")
        npass = len(re.findall(r"\[PASS\] blocksweep handover-selftest: rank \d+, .* round 2: %d packets" % (p - 1),
                               text))
        print("  H %d ranks: exit %d, witness %s, %d of %d ranks PASS" % (p, rc, block_run.witness(text, p), npass, p))
        if rc != 0 or not block_run.witness(text, p):
            fails.append("H1: %d ranks: exit %d, witness %s" % (p, rc, block_run.witness(text, p)))
        if npass != p:
            fails.append("H2: %d ranks: %d [PASS] lines, %s" % (p, npass, "; ".join(re.findall(r"\[FAIL\][^\n]*", text))[:300]))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] mpi-handover: every packet bit for bit, in source-rank order, at 3 and 4 ranks")


if __name__ == "__main__":
    main()

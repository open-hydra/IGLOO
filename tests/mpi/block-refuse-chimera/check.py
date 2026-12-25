#!/usr/bin/env python3
"""mpi-block-refuse-chimera: a chimera (102) face whose donor block another rank owns is refused at set-up.

    check.py <mpiexec> <numproc-flag> <blocksweep>

infrastructure/chimera-2blk-mollify's deck (two overlapping blocks joined by 102 faces) at 2 ranks x 1 thread,
`blocksweep --owner 0,1 --setup-only`:
  R1  the run reports 2 ranks and exits non-zero
  R2  it stops with 'chimera across ranks is not supported' and writes no particle file"""
import glob
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
MSG = "chimera across ranks is not supported"


def main():
    mpiexec, flag, exe = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    dd = os.path.join(HERE, "OUTPUT", "n2")
    block_run.case_deck(dd, os.path.join("infrastructure", "chimera-2blk-mollify"))
    rc, text = block_run.launch(mpiexec, flag, 2, [exe, "--owner", "0,1", "--setup-only"], dd, "run")
    dats = glob.glob(os.path.join(dd, "OUTPUT", "*.dat"))
    print("  R 2 ranks: exit %d, witness %s, %r %s, %d particle files" %
          (rc, block_run.witness(text, 2), MSG, "found" if MSG in text else "NOT found", len(dats)))
    fails = []
    if rc == 0 or not block_run.witness(text, 2):
        fails.append("R1: exit %d, witness %s" % (rc, block_run.witness(text, 2)))
    if MSG not in text or dats:
        fails.append("R2: %r %s, %d particle files" % (MSG, "found" if MSG in text else "not found", len(dats)))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] mpi-block-refuse-chimera: a chimera face across two ranks is refused at set-up")


if __name__ == "__main__":
    main()

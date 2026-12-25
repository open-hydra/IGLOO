#!/usr/bin/env python3
"""mpi-partner-refuse: set_partner_face refuses an argument out of its range.

    check.py <mpiexec> <numproc-flag> <blocksweep>

A 2-block box at gas order 2 (tools/make_box_case.py --blocks 2, drag-stokes's input.ini with gas-order = 2), map
0,1, 2 ranks x 1 thread: `blocksweep --bad-partner KIND` sets up, then makes one set_partner_face call on its first
rank face with one argument out of range and the others valid:
  P-block   block beyond the mesh          'the block is not in the mesh'
  P-owner   a block another rank owns      'a block another rank owns'
  P-face    face 7                         'face 1-6, layer 1 or 2'
  P-layer   layer 3                        'face 1-6, layer 1 or 2'
  P-extent  arrays one cell longer         'the arrays are not the face's cell range'
each run: the rank witness, every rank's set-up done, a non-zero exit, the message, and no rank returning from the call."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
LEGS = (("block", "the block is not in the mesh"), ("owner", "a block another rank owns"),
        ("face", "face 1-6, layer 1 or 2"), ("layer", "face 1-6, layer 1 or 2"),
        ("extent", "the arrays are not the face's cell range"))


def main():
    mpiexec, flag, exe = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    ini = open(os.path.join(block_run.TESTS, "standard", "drag-stokes", "input.ini")).read()
    assert ini.count("gas-order    = 1\n") == 1
    ini = ini.replace("gas-order    = 1\n", "gas-order    = 2\n")
    fails = []
    for kind, msg in LEGS:
        dd = os.path.join(HERE, "OUTPUT", kind)
        block_run.box_deck(dd, ["--blocks", "2"], ini)
        rc, text = block_run.launch(mpiexec, flag, 2, [exe, "--owner", "0,1", "--bad-partner", kind], dd, "run")
        ndone, nret = text.count(": set-up done"), text.count(": set_partner_face %s returned" % kind)
        ok = rc != 0 and msg in text and block_run.witness(text, 2) and ndone == 2 and nret == 0
        print("  P-%s: exit %d, witness %s, %d ranks set up, %d returned, %r %s" %
              (kind, rc, block_run.witness(text, 2), ndone, nret, msg, "found" if msg in text else "NOT found"))
        if not ok:
            fails.append("P-%s: exit %d, %d ranks set up, %d returned, %r %s" %
                         (kind, rc, ndone, nret, msg, "found" if msg in text else "not found"))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] mpi-partner-refuse: each argument of set_partner_face out of its range is refused")


if __name__ == "__main__":
    main()

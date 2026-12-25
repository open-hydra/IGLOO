#!/usr/bin/env python3
"""mpi-block-refuse-map: an owner map that does not fit the mesh or the run is refused at set-up.

    check.py <mpiexec> <numproc-flag> <blocksweep>

A 2-block box (tools/make_box_case.py --blocks 2, drag-stokes's input.ini) at 2 ranks x 1 thread, four runs of
blocksweep:
  M1  --owner 0 --setup-only     (one owner for two blocks): '1 owners for a mesh of 2 blocks'
  M2  --owner 0,2 --setup-only   (rank 2 in a 2-rank run):   'an owner is not a rank of this run'
  M3  --owner 0,1 --owner-rank 1 1,0 --setup-only  (rank 1 given another valid map): 'the ranks were given different
      owner maps', and no rank ends its set-up
  M4  --owner 0,1 --late-owner   (the map after setup_static): 'set_block_owner: after setup_static', and no rank
      returns from the call
each run reporting its 2 ranks and exiting non-zero."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
LEGS = (("M1", ["--owner", "0", "--setup-only"], "1 owners for a mesh of 2 blocks", None),
        ("M2", ["--owner", "0,2", "--setup-only"], "an owner is not a rank of this run", None),
        ("M3", ["--owner", "0,1", "--owner-rank", "1", "1,0", "--setup-only"], "the ranks were given different owner maps",
         ": set-up done"),
        ("M4", ["--owner", "0,1", "--late-owner"], "set_block_owner: after setup_static",
         ": set_block_owner after setup_static returned"))


def main():
    mpiexec, flag, exe = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    ini = open(os.path.join(block_run.TESTS, "standard", "drag-stokes", "input.ini")).read()
    fails = []
    for tag, args, msg, past in LEGS:
        dd = os.path.join(HERE, "OUTPUT", tag)
        block_run.box_deck(dd, ["--blocks", "2"], ini)
        rc, text = block_run.launch(mpiexec, flag, 2, [exe] + args, dd, "run")
        npast = text.count(past) if past else 0
        ok = rc != 0 and msg in text and block_run.witness(text, 2) and npast == 0
        print("  %s %s: exit %d, witness %s, %r %s%s" % (tag, " ".join(args), rc, block_run.witness(text, 2), msg,
                                                       "found" if msg in text else "NOT found",
                                                       ", %d ranks past the call" % npast if past else ""))
        if not ok:
            fails.append("%s: %s: exit %d, %r %s%s" % (tag, " ".join(args), rc, msg, "found" if msg in text else "not found",
                                                      ", %d ranks past the call" % npast if past else ""))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] mpi-block-refuse-map: a map of the wrong length, naming a rank outside the run, differing between "
          "ranks or given after set-up is refused")


if __name__ == "__main__":
    main()

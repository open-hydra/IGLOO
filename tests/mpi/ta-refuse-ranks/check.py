#!/usr/bin/env python3
"""mpi-ta-refuse-ranks: a time-accurate run on two MPI ranks is refused at set-up.

Run from the case directory after `mpiexec -n 2 IGLOO 1>run_out.txt 2>run_err.txt; echo $? > rc.txt`. PASS requires:
  1. the solver reported its two ranks ("MPI ranks = 2": a serial binary would refuse nothing);
  2. a non-zero exit (mpiexec's code for a rank's error stop, whatever its value);
  3. the error stop's payload in run_err.txt;
  4. nothing set up past the choke point: no "Placing particles" line, no OUTPUT/*.dat.
"""
import glob
import sys

PAYLOAD = "IGLOO: [IGLOO-Numerics] time-accurate = true runs on one MPI rank"
fails = []
rc = int(open("rc.txt").read().split()[0])
out = open("run_out.txt", errors="replace").read()
err = open("run_err.txt", errors="replace").read()
print("  mpiexec exit %d" % rc)
if "MPI ranks = 2" not in out:
    fails.append("the solver did not report 2 ranks -- is this tree's IGLOO an MPI build?")
if rc == 0:
    fails.append("exit 0: the run was not refused")
if PAYLOAD not in err:
    fails.append("the payload %r is not in run_err.txt" % PAYLOAD)
if "Placing particles" in out or glob.glob("OUTPUT/*.dat"):
    fails.append("the run went past set-up")
if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] mpi-ta-refuse-ranks: a time-accurate run on two ranks is refused at set-up")

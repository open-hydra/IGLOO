#!/usr/bin/env python3
"""step-out-midstep: a writeout between Shared_Step_Stage and Shared_Step_End stops (stepdrive midout: one step of 1
stage begun, its stage taken, then writeout).

The exit code, stdout and stderr go to OUTPUT/midout/{rc.txt,run_out.txt,run_err.txt}; tools/check_refusal.py judges
them there (exit code IGLOO_ERROR_STOP_RC, the stop payload); the stage must have been taken (STAGE 1 taken in the step
log) and writeout must not have returned (no RETURNED writeout), and no source file is written.

Usage: check.py <stepdrive>
"""
import glob
import os
import subprocess
import sys

TOOLS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools")
PAYLOAD = "IGLOO: writeout: inside a time-accurate step (Shared_Step_End first)"

d = os.path.join("OUTPUT", "midout")
os.makedirs(d, exist_ok=True)
p = subprocess.run([sys.argv[1], "midout"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
open(os.path.join(d, "run_out.txt"), "wb").write(p.stdout)
open(os.path.join(d, "run_err.txt"), "wb").write(p.stderr)
open(os.path.join(d, "rc.txt"), "w").write("%d\n" % p.returncode)
log = open(os.path.join("OUTPUT", "step-log.txt")).read()
rc = 0
if "STAGE 1 taken" not in log:
    print("[FAIL] midout: the stage was not taken")
    rc = 1
if "RETURNED writeout" in log:
    print("[FAIL] midout: writeout returned inside a step")
    rc = 1
if glob.glob(os.path.join("OUTPUT", "source*")):
    print("[FAIL] midout: a source file was written inside a step")
    rc = 1
if subprocess.call([sys.executable, "-B", os.path.join(TOOLS, "check_refusal.py"), PAYLOAD], cwd=d) != 0:
    rc = 1
sys.exit(rc)

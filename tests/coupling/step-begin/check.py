#!/usr/bin/env python3
"""step-begin: Shared_Step_Begin without a step give_step accepted must stop (`stepdrive begin 2`).

The driver's exit code, stdout and stderr go to OUTPUT/{rc.txt,run_out.txt,run_err.txt}; tools/check_refusal.py
judges them there (exit code IGLOO_ERROR_STOP_RC, the stop payload, nothing placed or integrated), and the run left no
particle file in OUTPUT/.

Usage: check.py <stepdrive>
"""
import glob
import os
import subprocess
import sys

TOOLS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools")
PAYLOAD = "IGLOO: Shared_Step_Begin: give_step has not accepted a step"

p = subprocess.run([sys.argv[1], "begin", "2"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
open("OUTPUT/run_out.txt", "wb").write(p.stdout)
open("OUTPUT/run_err.txt", "wb").write(p.stderr)
open("OUTPUT/rc.txt", "w").write("%d\n" % p.returncode)
rc = subprocess.call([sys.executable, "-B", os.path.join(TOOLS, "check_refusal.py"), PAYLOAD], cwd="OUTPUT")
dat = glob.glob("OUTPUT/*.dat")
if dat:
    print("[FAIL] the refused step wrote %s" % dat)
    rc = 1
sys.exit(rc)

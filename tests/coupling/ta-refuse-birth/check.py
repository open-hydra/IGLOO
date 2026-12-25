#!/usr/bin/env python3
"""ta-refuse-birth: add_birth_rate in a time-accurate run must stop (`stepdrive birth`).

The driver's exit code, stdout and stderr go to OUTPUT/{rc.txt,run_out.txt,run_err.txt}; tools/check_refusal.py
judges them there (exit code IGLOO_ERROR_STOP_RC, the stop payload, nothing placed or integrated), and the run left no
particle file in OUTPUT/. A driver that returns from the call logs the birth's answer and, after one step, the parcels
of the 0-group line and the births still queued (BIRTH, LIVE lines of OUTPUT/step-log.txt), printed on a failure.

Usage: check.py <stepdrive>
"""
import glob
import os
import subprocess
import sys

TOOLS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools")
PAYLOAD = "IGLOO: add_birth_rate: [IGLOO-Numerics] time-accurate = true takes no birth"

p = subprocess.run([sys.argv[1], "birth"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
open("OUTPUT/run_out.txt", "wb").write(p.stdout)
open("OUTPUT/run_err.txt", "wb").write(p.stderr)
open("OUTPUT/rc.txt", "w").write("%d\n" % p.returncode)
rc = subprocess.call([sys.executable, "-B", os.path.join(TOOLS, "check_refusal.py"), PAYLOAD], cwd="OUTPUT")
dat = glob.glob("OUTPUT/*.dat")
if dat:
    print("[FAIL] the refused birth wrote %s" % dat)
    rc = 1
if rc != 0 and os.path.exists("OUTPUT/step-log.txt"):
    for line in open("OUTPUT/step-log.txt"):
        if line.startswith(("BIRTH", "LIVE")):
            print("  step-log: " + line.rstrip())
sys.exit(rc)

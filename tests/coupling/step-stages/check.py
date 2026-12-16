#!/usr/bin/env python3
"""step-stages: a step offered for 3 stages and begun with 1 stops (`stepdrive stages`: next_step(3), give_step of
the offer, Shared_Step_Begin(1)).

The driver's exit code, stdout and stderr go to OUTPUT/{rc.txt,run_out.txt,run_err.txt}; tools/check_refusal.py
judges them there (exit code IGLOO_ERROR_STOP_RC, the stop payload); the step must have been taken by give_step
and Shared_Step_Begin must not have returned.

Usage: check.py <stepdrive>
"""
import os
import subprocess
import sys

TOOLS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools")
PAYLOAD = "IGLOO: Shared_Step_Begin: the step was offered for 3 stages (next_step), begun with 1"

p = subprocess.run([sys.argv[1], "stages"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
open("OUTPUT/run_out.txt", "wb").write(p.stdout)
open("OUTPUT/run_err.txt", "wb").write(p.stderr)
open("OUTPUT/rc.txt", "w").write("%d\n" % p.returncode)
log = open("OUTPUT/step-log.txt").read()
print("  exit %d; %s" % (p.returncode, " ".join(log.split())))
rc = subprocess.call([sys.executable, "-B", os.path.join(TOOLS, "check_refusal.py"), PAYLOAD], cwd="OUTPUT")
if "OFFERED" not in log or "||" not in log:
    print("[FAIL] give_step did not take the offer")
    rc = 1
if "RETURNED begin" in log:
    print("[FAIL] Shared_Step_Begin returned on a step offered for other stages")
    rc = 1
sys.exit(rc)

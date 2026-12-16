#!/usr/bin/env python3
"""step-sequence: after a completed step, Shared_Step_Stage, Shared_Step_Events and Shared_Step_End without
Shared_Step_Begin each stop (`stepdrive seq stage|events|end`: one step of 1 stage, then the call alone).

Each leg's exit code, stdout and stderr go to OUTPUT/<call>/{rc.txt,run_out.txt,run_err.txt}; tools/check_refusal.py
judges them there (exit code IGLOO_ERROR_STOP_RC, the stop payload), and the call must not have returned (no
`RETURNED <call>` in the step log).

Usage: check.py <stepdrive>
"""
import os
import subprocess
import sys

TOOLS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools")
LEGS = {"stage": "IGLOO: Shared_Step_Stage: no step has begun (Shared_Step_Begin first)",
        "events": "IGLOO: Shared_Step_Events: no step has begun (Shared_Step_Begin first)",
        "end": "IGLOO: Shared_Step_End: no step has begun (Shared_Step_Begin first)"}

rc = 0
for call, payload in LEGS.items():
    d = os.path.join("OUTPUT", call)
    os.makedirs(d, exist_ok=True)
    p = subprocess.run([sys.argv[1], "seq", call], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    open(os.path.join(d, "run_out.txt"), "wb").write(p.stdout)
    open(os.path.join(d, "run_err.txt"), "wb").write(p.stderr)
    open(os.path.join(d, "rc.txt"), "w").write("%d\n" % p.returncode)
    log = open(os.path.join("OUTPUT", "step-log.txt")).read()
    print("  seq %s: exit %d, step 1 ended %s, the call returned %s" % (call, p.returncode, "STEP 1 ended" in log,
                                                                     ("RETURNED " + call) in log))
    if "STEP 1 ended" not in log:
        print("[FAIL] seq %s: the first step did not end" % call)
        rc = 1
    if ("RETURNED " + call) in log:
        print("[FAIL] seq %s: Shared_Step_%s returned without a step begun" % (call, call.capitalize()))
        rc = 1
    if subprocess.call([sys.executable, "-B", os.path.join(TOOLS, "check_refusal.py"), payload], cwd=d) != 0:
        rc = 1
sys.exit(rc)

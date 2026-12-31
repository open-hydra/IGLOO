#!/usr/bin/env python3
"""step-out-midstep: a writeout, and a write_population, between Shared_Step_Stage and Shared_Step_End stop
(stepdrive midout and midpop: one step of 1 stage begun, its stage taken, then writeout or
write_population(OUTPUT/midpop.bin)); so does a write_population between Shared_Step_Begin and the first stage
(midpop0).

Each leg's exit code, stdout and stderr go to OUTPUT/<leg>/{rc.txt,run_out.txt,run_err.txt}; tools/check_refusal.py
judges them there (exit code IGLOO_ERROR_STOP_RC, the stop payload); the step must have begun (BEGUN in the step log)
and, but for midpop0, its stage been taken (STAGE 1 taken), and the call must not have returned (no RETURNED line),
and nothing is written: no source file (midout), no OUTPUT/midpop.bin (midpop, midpop0).

Usage: check.py <stepdrive>
"""
import glob
import os
import subprocess
import sys

TOOLS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools")
POP = "IGLOO: write_population: inside a time-accurate step (Shared_Step_End first)"
LEGS = (("midout", "writeout", "IGLOO: writeout: inside a time-accurate step (Shared_Step_End first)"),
        ("midpop", "write_population", POP), ("midpop0", "write_population", POP))

rc = 0
for mode, call, payload in LEGS:
    d = os.path.join("OUTPUT", mode)
    os.makedirs(d, exist_ok=True)
    for f in glob.glob(os.path.join("OUTPUT", "source*")) + glob.glob(os.path.join("OUTPUT", "midpop.bin")):
        os.remove(f)
    p = subprocess.run([sys.argv[1], mode], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    open(os.path.join(d, "run_out.txt"), "wb").write(p.stdout)
    open(os.path.join(d, "run_err.txt"), "wb").write(p.stderr)
    open(os.path.join(d, "rc.txt"), "w").write("%d\n" % p.returncode)
    log = open(os.path.join("OUTPUT", "step-log.txt")).read()
    if "BEGUN" not in log or ("STAGE 1 taken" in log) != (mode != "midpop0"):
        print("[FAIL] %s: the step %s begun, its stage %s taken" % (mode, "was" if "BEGUN" in log else "was not",
                                                                   "was" if "STAGE 1 taken" in log else "was not"))
        rc = 1
    if "RETURNED " + call in log:
        print("[FAIL] %s: %s returned inside a step" % (mode, call))
        rc = 1
    if glob.glob(os.path.join("OUTPUT", "source*")) or os.path.exists(os.path.join("OUTPUT", "midpop.bin")):
        print("[FAIL] %s: a file was written inside a step" % mode)
        rc = 1
    if subprocess.call([sys.executable, "-B", os.path.join(TOOLS, "check_refusal.py"), payload], cwd=d) != 0:
        rc = 1
sys.exit(rc)

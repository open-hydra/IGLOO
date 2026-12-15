#!/usr/bin/env python3
"""step-offer-gas: the offer stops on a gas it cannot rate, naming the parcel and the cell (`stepdrive gas <what>`:
the first parcel's cell, (1, 10, 3, 3) of deck A, given a NaN temperature, a temperature of -1 K or a NaN conductivity,
then next_step(1)).

Each leg must stop (exit 1, the run's failure stop) with "[IGLOO] ABORT: IGLOO: time-accurate offer: parcel 1 sees a
gas that is not finite or not above 0 K in cell 1 10 3 3" on stdout, and next_step must not have returned (no OFFERED
line in the step log).

Usage: check.py <stepdrive>
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

WANT = ("[IGLOO] ABORT: IGLOO: time-accurate offer: parcel 1 sees a gas that is not finite or not above 0 K in "
        "cell 1 10 3 3")
fails = []
drv = sys.argv[1]
for what in ("nan-t", "neg-t", "nan-k"):
    rc, out, err, log = st.run(drv, ["gas", what], what, expect_rc=None)
    line = next((ln.strip() for ln in out.splitlines() if "ABORT" in ln), "")
    offered = [ln for ln in log if ln.startswith("OFFERED")]
    print("  %s: exit %d, %s; %s" % (what, rc, line or "(no stop)", offered[0] if offered else "no offer"))
    if rc != 1 or line != WANT or offered:
        fails.append("%s: exit %d, %r, %r; expected exit 1 with %r and no offer" % (what, rc, line, offered, WANT))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-offer-gas: the offer stops on a gas it cannot rate")

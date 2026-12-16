#!/usr/bin/env python3
"""step-lost: a parcel that ends a step in no cell is counted and reported once, at the end of the step's events.

Deck A, the three parcels of pop.txt. `stepdrive lost`: two 1-stage steps at the offer; before the first step's events
the first parcel is marked lost (no natural fixture loses a parcel: the driver plants it).
  L1  one warning, of step 1: " [WARNING] step 1: 1 parcel(s) whose end position no cell holds: ended, bc 0 in the
      exit records"; none of step 2
  L2  the exit records hold parcel 1 with bc 0, and only it
  L3  two parcels live after each step

Usage: check.py <stepdrive>
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

WANT = [" [WARNING] step 1: 1 parcel(s) whose end position no cell holds: ended, bc 0 in the exit records"]
fails = []
drv = sys.argv[1]
rc, out, err, log = st.run(drv, ["lost"], "lost", fails=fails)
if rc == 0:
    warn = [ln for ln in out.splitlines() if "no cell holds" in ln]
    print("  warnings: %r" % warn)
    if warn != WANT:
        fails.append("L1 warnings %r, expected %r" % (warn, WANT))
    rows = []
    for ln in open("OUTPUT/outloc-A.dat").read().splitlines():
        w = ln.split()
        try:
            rows.append([float(x) for x in w])
        except ValueError:
            continue
    exits = [(int(r[8]), int(r[10])) for r in rows if len(r) == 12]
    print("  exit records (ID, bc): %r" % exits)
    if exits != [(1, 0)]:
        fails.append("L2 exit records (ID, bc) %r, expected [(1, 0)]" % exits)
    live = [ln.split() for ln in log if ln.startswith("LIVE")]
    if [(int(a), int(b)) for _, a, b in live] != [(1, 2), (2, 2)]:
        fails.append("L3 live parcels per step %r, expected 2 and 2" % live)

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-lost: a parcel no cell holds is counted and reported once per step")

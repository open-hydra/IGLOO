#!/usr/bin/env python3
"""step-offer: the step IGLOO offers (next_step) and what give_step accepts, on a frozen gas at rest.

step-books' three parcels at T = T_g (slip 1 m/s), Stokes drag, Ranz-Marshall heat (the offer evaluates the heat law at the
parcel's Reynolds number: cell X is heat-bound). `stepdrive offer p`, p = 1, 2, 3:
  F  both offers equal each other and r1 / 337.886 (the section's oracle, derive_gates.py) to 1e-12
  P  OUTPUT/pre.bin == OUTPUT/post.bin byte for byte: two next_step calls changed no parcel
  T  relaxation_time = the 40 um parcel's drag time to 1e-12
  G  give_step's answers: before next_step, longer than the offer, negative, zero, NaN, 1e-13 over, the offer, and the
     offer again after a whole step

Usage: check.py <stepdrive>
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

OFFER = {1: 1.323563914042e-04, 2: 5.377911736888e-04, 3: 1.164884135145e-03}
TAU = 1.456790123457e-02
NOT_GIVEN = "next_step has not given the step IGLOO can take"
NOT_POS = "the step is not a positive finite number"
ANSWERS = {"before-next": NOT_GIVEN, "longer": "the step is longer than IGLOO can take (next_step)",
           "negative": NOT_POS, "zero": NOT_POS, "nan": NOT_POS, "within": "", "taken": "", "stale": NOT_GIVEN}

fails = []
drv = sys.argv[1]
for p in (1, 2, 3):
    tag = "offer-p%d" % p
    rc, out, err, log = st.run(drv, ["offer", p], tag, fails=fails)
    if rc != 0:
        continue
    lg = st.parse_log(log)
    a, b = lg["OFFERED"]
    print("  p=%d: offer %.12e (oracle %.12e), relaxation time %.12e" % (p, a, OFFER[p], lg["TAU"]))
    if a != b or st.rel(a, OFFER[p]) > 1e-12:
        fails.append("F p=%d: offers %.16e, %.16e, expected %.12e (rel %.2e)" % (p, a, b, OFFER[p], st.rel(a, OFFER[p])))
    if open("OUTPUT/pre.bin", "rb").read() != open("OUTPUT/post.bin", "rb").read():
        fails.append("P p=%d: pre.bin and post.bin differ" % p)
    if st.rel(lg["TAU"], TAU) > 1e-12:
        fails.append("T p=%d: relaxation_time %.16e, expected %.12e" % (p, lg["TAU"], TAU))
    for k, want in ANSWERS.items():
        got = lg["OFFER"].get(k)
        if got != want:
            fails.append("G p=%d %s: %r, expected %r" % (p, k, got, want))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-offer: the offer, its invariance and give_step's answers")

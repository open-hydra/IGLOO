#!/usr/bin/env python3
"""step-zero-time: a parcel at time 0 is live (a slot is free only when its time is < 0).

One parcel (20 um, u = 1 m/s, T = T_g) read at time 0 from the text file, and from a binary slot of time 0:
  (1) `stepdrive pop OUTPUT/a.bin OUTPUT/b.bin`        a.bin's slot has time 0
  (2) `stepdrive run 1 1e-4 1 OUTPUT/t.bin`            from the text
  (3) `stepdrive run 1 1e-4 1 OUTPUT/u.bin OUTPUT/a.bin` from the binary slot of time 0
  Z  (2) and (3) advanced the parcel at step 1: a PARCEL line of age 1e-4 (1e-14) and u_x = 1 - dt/tau (1e-12); t.bin's
     slot has time 1e-4 (written back live); t.bin == u.bin byte for byte

Usage: check.py <stepdrive>
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

DT = 1.0e-4
fails = []
drv = sys.argv[1]
rc, out, err, log = st.run(drv, ["pop", "OUTPUT/a.bin", "OUTPUT/b.bin"], "pop", fails=fails)
if rc == 0:
    s = st.decode_pop("OUTPUT/a.bin")[2][0][1][0][1][0]
    if s["time"] != 0.0:
        fails.append("a.bin's slot has time %r, not 0" % s["time"])
want = 1.0 - DT / st.tau(2.0e-5)
for tag, args in (("text", ["run", 1, DT, 1, "OUTPUT/t.bin"]), ("binary", ["run", 1, DT, 1, "OUTPUT/u.bin",
                                                                            "OUTPUT/a.bin"])):
    rc, out, err, log = st.run(drv, args, tag, fails=fails)
    if rc != 0:
        continue
    lg = st.parse_log(log)
    if len(lg["PARCEL"]) != 1:
        fails.append("%s: %d PARCEL lines, %d FREE (expected 1, 0)" % (tag, len(lg["PARCEL"]), len(lg["FREE"])))
        continue
    par = lg["PARCEL"][0]
    print("  %s: age %.16e, u_x %.16e (expected %.16e)" % (tag, par["age"], par["v"][0], want))
    if st.rel(par["age"], DT) > 1e-14:
        fails.append("%s: age %.16e, expected %g" % (tag, par["age"], DT))
    if st.rel(par["v"][0], want) > 1e-12:
        fails.append("%s: u_x %.16e, expected %.16e (rel %.2e)" % (tag, par["v"][0], want, st.rel(par["v"][0], want)))
if os.path.isfile("OUTPUT/t.bin"):
    s = st.decode_pop("OUTPUT/t.bin")[2][0][1][0][1][0]
    if not s["time"] >= 0.0 or st.rel(s["time"], DT) > 1e-14:
        fails.append("t.bin's slot has time %r, expected 1e-4" % s["time"])
    if not os.path.isfile("OUTPUT/u.bin") or open("OUTPUT/t.bin", "rb").read() != open("OUTPUT/u.bin", "rb").read():
        fails.append("t.bin and u.bin differ")

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-zero-time: a parcel at time 0, from the text and from a binary slot, is advanced at step 1")

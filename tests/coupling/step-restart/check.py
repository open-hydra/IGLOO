#!/usr/bin/env python3
"""step-restart: N steps, a binary population written, read back and N more steps = 2N steps in one go, byte for byte.

Deck R (two blocks joined by 101, 201 on the y faces, gas U = 10 m/s along x), five parcels, Stokes drag and heat; two
leave through x = 0.15, one in each half (steps 7 and 13). Every driver call at OMP_NUM_THREADS=1 (byte gates of a run
whose stages deposit with atomics: one thread).
  (1) `run 3 1e-4 20 OUTPUT/full.bin`                      the one-go run; its exit file kept as full-outloc-A.dat
  (2) `run 3 1e-4 10 OUTPUT/half.bin`                      a new run: replaces outloc-A.dat
  (3) `run 3 1e-4 10 OUTPUT/cont.bin OUTPUT/half.bin`      a continuation: appends to it
  R1  full.bin == cont.bin byte for byte
  R2  outloc-A.dat == full-outloc-A.dat byte for byte: the header, the zone line, parcel 3's row (age 7e-4, bc 400,
      x 0.15) from (2), parcel 5's (age 1.3e-3) from (3)
  R3  (2)'s log shows slot 3 free; the SRC lines of (1) and (3) within 1e-12 of the field's largest |value|; their
      TAU lines equal as text

Usage: check.py <stepdrive>
"""
import os
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

fails = []
drv = sys.argv[1]
rc1, _, _, log1 = st.run(drv, ["run", 3, 1e-4, 20, "OUTPUT/full.bin"], "full", threads=1, fails=fails)
if rc1 == 0:
    shutil.copy("OUTPUT/outloc-A.dat", "OUTPUT/full-outloc-A.dat")
rc2, _, _, log2 = st.run(drv, ["run", 3, 1e-4, 10, "OUTPUT/half.bin"], "half", threads=1, fails=fails)
if rc2 == 0:
    shutil.copy("OUTPUT/outloc-A.dat", "OUTPUT/half-outloc-A.dat")
rc3, _, _, log3 = st.run(drv, ["run", 3, 1e-4, 10, "OUTPUT/cont.bin", "OUTPUT/half.bin"], "cont", threads=1,
                         fails=fails)
if rc1 == rc2 == rc3 == 0:
    if open("OUTPUT/full.bin", "rb").read() != open("OUTPUT/cont.bin", "rb").read():
        a, b = st.decode_pop("OUTPUT/full.bin"), st.decode_pop("OUTPUT/cont.bin")
        fails.append("R1 full.bin and cont.bin differ (times %r, %r; slots %d, %d)"
                     % (a[1], b[1], len(a[2][0][1][0][1]), len(b[2][0][1][0][1])))
    one, two = open("OUTPUT/full-outloc-A.dat", "rb").read(), open("OUTPUT/outloc-A.dat", "rb").read()
    rows = [ln.split() for ln in one.decode().splitlines()[2:] if ln.strip()]
    print("  exit rows of the one-go run: %s" % [(r[8], r[9], r[10], r[0]) for r in rows])
    if one != two:
        fails.append("R2 the continued exit file differs from the one-go run's (%d vs %d bytes)" % (len(two), len(one)))
    want = [("3", 7.0e-4), ("5", 1.3e-3)]
    if len(rows) != 2 or any(r[8] != i or st.rel(float(r[9]), t) > 1e-8 or r[10] != "400" or abs(float(r[0]) - 0.15)
                             > 1e-6 for r, (i, t) in zip(rows, want)):
        fails.append("R2 exit rows %r, expected parcels 3 (age 7e-4) and 5 (age 1.3e-3) at x 0.15, bc 400" % rows)
    l1, l2, l3 = st.parse_log(log1), st.parse_log(log2), st.parse_log(log3)
    if (1, 1, 3) not in {f[:3] for f in l2["FREE"]}:
        fails.append("R3 the half run's log shows no free slot 3: %r" % l2["FREE"])
    s1, s3 = dict(l1["SRC"]), dict(l3["SRC"])
    big = max(max(abs(x) for x in q) for q in s1.values()) or 1.0
    worst = max(max(abs(a - b) for a, b in zip(s1[c], s3.get(c, [float("inf")] * 4))) for c in s1) / big
    print("  SRC (1) vs (3): largest difference %.3e of the largest |value| %.6e" % (worst, big))
    if worst > 1e-12 or set(s1) != set(s3):
        fails.append("R3 the SRC lines of (1) and (3) differ by %.3e of the field's scale" % worst)
    t1 = [ln for ln in log1 if ln.startswith("TAU")]
    t3 = [ln for ln in log3 if ln.startswith("TAU")]
    if t1 != t3 or not t1:
        fails.append("R3 TAU lines %r and %r differ" % (t1, t3))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-restart: 10 + 10 steps through a binary population file are 20 steps in one go, byte for byte")

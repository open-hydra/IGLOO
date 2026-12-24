#!/usr/bin/env python3
"""step-wedge-pop: the population files of a time-accurate run on an axisymmetric wedge (tests/standard/swirl-wedge's
frozen gas, gas order 2, Stokes drag, no heat; parcels of N = 1, d 0.6 mm).
  T1  `stepdrive pop OUTPUT/a.bin OUTPUT/b.bin` on a text file of two parcels: T at x 0.105 + 0.137 dx, r 0.507,
      theta 2.3 delta with v = R(2.3 delta) (0.9, 0.01, 0.1), outside the sector, and C at x 0.1137, r 0.4, theta
      0.2 delta with v = R(0.2 delta) (0.9, 0, 0.08), inside it: stdout carries ` [IGLOO] population file pop.txt: 1
      parcels outside the wedge sector turned into it (position and velocity)` once; a.bin holds T turned back by 2
      sectors (position to 1e-15 m, momentum M R(-2 delta) v to 1e-15 of M |v|) and C as the file gives it (1e-15 m:
      the text read's rounding); b.bin = a.bin (bytes)
  T2  a copy of a.bin with C's position and momentum turned by +2 delta (its x-y projection stays in its cell):
      `stepdrive run 1 0.01 1 OUTPUT/o.bin OUTPUT/out.bin` exits 1 on "[FAIL] IGLOO: the population file
      OUTPUT/out.bin: parcel 2 of A lies outside the wedge sector, in cell (b,i,j,k) (a file of another mesh?)" with
      C's cell; a.bin itself runs (exit 0)
  T3  three parcels that fold at most steps (step-wedge's P1, P3, and T), one thread: `stepdrive run 2 0.05 20` = 10
      steps, then 10 more from the first run's binary population (bytes of the end populations)
Usage: check.py <stepdrive>"""
import filecmp
import math
import os
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import step_tools as st  # noqa: E402
import wedge_tools as wt  # noqa: E402

D = wt.DELTA
TF = 2.3 * D
X0 = 0.105 + 0.137 * wt.DX
T = ([X0, 0.507 * math.cos(TF), 0.507 * math.sin(TF)], wt.rot([0.9, 0.01, 0.1], TF), 1.0)
C = ([0.1137, 0.4 * math.cos(0.2 * D), 0.4 * math.sin(0.2 * D)], wt.rot([0.9, 0.0, 0.08], 0.2 * D), 1.0)
NOTE = " [IGLOO] population file pop.txt: 1 parcels outside the wedge sector turned into it (position and velocity)"

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
INP = os.path.join(HERE, "INPUT")

# T1
dd = wt.write_leg(os.path.join(OUT, "text"), "a text population with a parcel outside the sector", [T, C], deck=INP)
rc, out, err, log = wt.leg(drv, dd, ["pop", "OUTPUT/a.bin", "OUTPUT/b.bin"], "pop", fails=fails)
slots = []
if rc == 0:
    n = sum(1 for ln in out.splitlines() if ln == NOTE)
    print("  T1: the notice %d time(s)" % n)
    if n != 1:
        fails.append("T1: the notice %r appears %d times, expected once" % (NOTE, n))
    try:
        _, _, mats = st.decode_pop(os.path.join(dd, "OUTPUT", "a.bin"))
        slots = sorted(mats[0][1][0][1], key=lambda s: s["ID"])
    except (OSError, ValueError, IndexError, KeyError) as exc:
        fails.append("T1: OUTPUT/a.bin unreadable: %s" % exc)
        mats, slots = None, []
    xf, vf, k = wt.fold(T[0], T[1])
    if len(slots) != 2 or k != 2:
        fails.append("T1: %d slots in a.bin (expected 2); the oracle turns T by %d sectors (expected 2)" % (len(slots),
                                                                                                        k))
    else:
        M = slots[0]["M"]
        ex = max(abs(a - b) for a, b in zip(slots[0]["U"][0:3], xf))
        ep = max(abs(a - M * b) for a, b in zip(slots[0]["U"][3:6], vf)) / (M * math.sqrt(sum(q * q for q in vf)))
        ec = max(abs(a - b) for a, b in zip(slots[1]["U"][0:3], C[0]))
        print("  T1: T in a.bin against the turned state: x %.1e m, momentum %.1e; C's position moved by %.1e m" % (
            ex, ep, ec))
        if not (ex <= 1e-15 and ep <= 1e-15):
            fails.append("T1: T's slot %r, expected x %r, momentum M %r" % (slots[0]["U"][0:6], xf, vf))
        if not (ec <= 1e-15):
            fails.append("T1: C's slot position %r, the file's %r" % (slots[1]["U"][0:3], C[0]))
    fa, fb = os.path.join(dd, "OUTPUT", "a.bin"), os.path.join(dd, "OUTPUT", "b.bin")
    if not (os.path.isfile(fa) and os.path.isfile(fb) and filecmp.cmp(fa, fb, shallow=False)):
        fails.append("T1: b.bin (written after reading a.bin back) differs from a.bin")

# T2
if len(slots) == 2:
    raw = bytearray(open(os.path.join(dd, "OUTPUT", "a.bin"), "rb").read())
    s = slots[1]
    xr, pr = wt.rot(s["U"][0:3], 2.0 * D), wt.rot(s["U"][3:6], 2.0 * D)
    struct.pack_into("<6d", raw, s["off"] + 68, *(xr + pr))
    open(os.path.join(dd, "OUTPUT", "out.bin"), "wb").write(raw)
    cell = "(%s)" % ",".join(str(c) for c in s["i"])
    want = ("[FAIL] IGLOO: the population file OUTPUT/out.bin: parcel 2 of A lies outside the wedge sector, in cell "
            "%s (a file of another mesh?)" % cell)
    if wt.row(xr[1]) != wt.row(s["U"][1]):
        fails.append("T2: the turned slot leaves its cell row (%d -> %d): the case needs it inside" % (
            wt.row(s["U"][1]), wt.row(xr[1])))
    for name, rcw, msg in (("a", 0, None), ("out", 1, want)):
        rc, out, err, _ = wt.leg(drv, dd, ["run", 1, 0.01, 1, "OUTPUT/o-%s.bin" % name, "OUTPUT/%s.bin" % name],
                                 "run-" + name, expect_rc=None)
        line = next((ln.strip() for ln in out.splitlines() if "[FAIL]" in ln), "")
        print("  T2: %s.bin: exit %d %s" % (name, rc, line or "(no refusal)"))
        if rc != rcw or (msg is not None and line != msg):
            fails.append("T2: %s.bin: exit %d with %r, expected exit %d%s" % (name, rc, line, rcw,
                                                                             "" if msg is None else " with %r" % msg))

# T3
P1 = ([X0, 0.5 + 0.137 * wt.DR, 0.0], [0.9, 0.0, 0.1], 1.0)
R3 = 0.3 + 0.137 * wt.DR
P3 = ([X0, R3 * math.cos(0.3 * D), R3 * math.sin(0.3 * D)], wt.rot([0.9, 0.0, 0.12], 0.3 * D), 1.0)
dd = wt.write_leg(os.path.join(OUT, "restart"), "a restart on a wedge", [P1, P3, T], deck=INP)
runs = (("full", ["run", 2, 0.05, 20, "OUTPUT/full.bin"]), ("half", ["run", 2, 0.05, 10, "OUTPUT/half.bin"]),
        ("second", ["run", 2, 0.05, 10, "OUTPUT/second.bin", "OUTPUT/half.bin"]))
ok = True
for tag, args in runs:
    rc, out, err, _ = wt.leg(drv, dd, args, tag, threads=1, fails=fails)
    ok = ok and rc == 0
if ok:
    fa, fb = os.path.join(dd, "OUTPUT", "full.bin"), os.path.join(dd, "OUTPUT", "second.bin")
    same = os.path.isfile(fa) and os.path.isfile(fb) and filecmp.cmp(fa, fb, shallow=False)
    print("  T3: 20 steps against 10 + 10 through the binary population: %s" % ("equal bytes" if same else "DIFFER"))
    if not same:
        fails.append("T3: the end population of 10 + 10 steps differs from that of 20 steps")

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-wedge-pop: population files on a wedge: the text fold and its notice, the binary refusal, a restart")

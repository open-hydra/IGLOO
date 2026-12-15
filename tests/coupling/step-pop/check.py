#!/usr/bin/env python3
"""step-pop: the population of pop.txt (the group column, material A of two groups) written to a binary file, read back, written again (stepdrive pop).

  P1  a.bin == b.bin byte for byte (write, read, write is a fixed point)
  P2  a.bin decoded: version 1, time 0, material A with two groups; group 1 lastID 2 with the file's rows 1 and 3 (IDs 1, 2), group 2 lastID 2 with rows 2 and 4 (IDs 1, 2); per slot block 1, the cell holding x,
      time 0, N, m = pi/6 rho d^3, M = N m, U = (x, M v, M (c_p T + |v|^2/2)) to 1e-14 of the text's values; the
      four RNG states distinct and non-zero
  P3  no "read without a group" notice
  P4  the step log holds POP live 4
  P5  one notice lists the steady sweep's keys input.ini sets: ode-solver, relative-tol, absolute-tol, [IGLOO-BC] ds

Usage: check.py <stepdrive>
"""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

PI6 = math.pi / 6.0
EXPECT = [(2, [0, 2]), (2, [1, 3])]  # per group: lastID, the pop.txt rows of its slots
NOTICE = []
INERT = [" [IGLOO] time-accurate: keys of the steady sweep, without effect here: [IGLOO-Numerics] ode-solver "
         "relative-tol absolute-tol [IGLOO-BC] ds"]

fails = []
drv = sys.argv[1]
rc, out, err, log = st.run(drv, ["pop", "OUTPUT/a.bin", "OUTPUT/b.bin"], "pop", fails=fails)

if rc == 0:
    if open("OUTPUT/a.bin", "rb").read() != open("OUTPUT/b.bin", "rb").read():
        fails.append("P1 a.bin and b.bin differ")
    rows = []
    for ln in open("pop.txt").read().splitlines()[1:]:
        w = ln.split()
        if w:
            rows.append([float(x) for x in w[-9:]])
    ver, t, mats = st.decode_pop("OUTPUT/a.bin")
    if ver != 1 or t != 0.0 or len(mats) != 1 or mats[0][0] != "A" or len(mats[0][1]) != 2:
        fails.append("P2 header: version %d, time %r, materials %r" % (ver, t, [(m[0], len(m[1])) for m in mats]))
    else:
        rngs = []
        for g, (want_last, want_rows) in enumerate(EXPECT):
            last, slots = mats[0][1][g]
            if last != want_last or len(slots) != len(want_rows):
                fails.append("P2 group %d: lastID %d, %d slots (expected %d, %d)" % (g + 1, last, len(slots),
                                                                                     want_last, len(want_rows)))
                continue
            for k, (s, r) in enumerate(zip(slots, want_rows)):
                x, v, T, d, N = rows[r][0:3], rows[r][3:6], rows[r][6], rows[r][7], rows[r][8]
                cell = [1, math.floor(x[0] / 0.0025) + 1, math.floor(x[1] / 0.01) + 1, math.floor(x[2] / 0.01) + 1]
                m = PI6 * st.RHO * d ** 3
                M = N * m
                U = list(x) + [M * vi for vi in v] + [M * (st.CP * T + 0.5 * sum(vi * vi for vi in v))]
                if s["ID"] != k + 1 or s["i"] != cell or s["time"] != 0.0:
                    fails.append("P2 group %d slot %d: ID %d, cell %s, time %r (expected %d, %s, 0)"
                                 % (g + 1, k + 1, s["ID"], s["i"], s["time"], k + 1, cell))
                pairs = [("N", s["N"], N), ("m", s["m"], m), ("M", s["M"], M), ("d", s["d"], d)] + \
                        [("U%d" % (j + 1), s["U"][j], U[j]) for j in range(7)]
                for nm, a, b in pairs:
                    if (b == 0.0 and a != 0.0) or (b != 0.0 and st.rel(a, b) > 1e-14):
                        fails.append("P2 group %d slot %d: %s = %r, expected %r (rel %.2e)"
                                     % (g + 1, k + 1, nm, a, b, st.rel(a, b) if b else abs(a)))
                rngs.append(s["rng"])
        if len(set(rngs)) != len(rngs) or 0 in rngs or len(rngs) != 4:
            fails.append("P2 RNG states %r: not four distinct non-zero values" % rngs)
    notes = [ln for ln in out.splitlines() if "read without a group" in ln]
    if notes != NOTICE:
        fails.append("P3 the notices are %r, expected %r" % (notes, NOTICE))
    pop = st.parse_log(log)["POP"]
    if pop.get("live") != "4":
        fails.append("P4 POP live %s, expected 4" % pop.get("live"))
    inert = [ln for ln in out.splitlines() if "without effect here" in ln]
    if inert != INERT:
        fails.append("P5 the inert-key notices are %r, expected %r" % (inert, INERT))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-pop: the population read from pop.txt is written, read back and written again unchanged")

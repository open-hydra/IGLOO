#!/usr/bin/env python3
"""step-wall: the wall file of a time-accurate run, the window-averaged rates of [IGLOO-Erosion] (stepdrive out).

Deck: erosion/wall-flux's INPUT, NoDrag, NoHeat, erosion/wall-laws's [IGLOO-Erosion] (A: Oka, B: Neilson-Gilchrist,
wall density 1800), particle-format = binary; pop.txt: step-snapshot's 15 parcels and three more of material A,
group 1, that reach the wall cell (1, 1) in one step after an earlier impact there in the same window. At dt 1e-4:
15 parcels reach the wall x = 0.15 (301) at steps 2, 3, 4 | 6, 7, 8 | 11, 12 (four in cell (1, 1)), 12, 14 | 16, 17,
19; one leaves through y = 0.05 (400). 1 stage, an output after every 5th step: windows of steps 1-5, 6-10, 11-15,
16-20 (wall-1, wall-2, wall-3, wall).
  W1  per window and wall cell, g-A, g-B, g-ero, rdot = the oracle's: sum of M (resp. M E) of the parcels that reach
      the cell in the window over (window duration x cell area), E the material's law at the parcel's speed and its
      angle from the wall; exactly 0 in the other cells (1e-12 relative)
  W2  conservation: per window and cell, g-<mat> x area x duration = the sum of M of the binary exit records with
      bc 301, that material, that cell and a time in the window, the window's ends the times of the step log's
      outputs (1e-13 relative)
  W3  one window of 20 steps: per cell and material, g x duration = the sum over W1's four windows (1e-13 relative)
  W4  a write due at the last step, then the run's last write: wall.tec = wall-4.tec byte for byte, one notice
      ' [IGLOO] wall window without a step: wall repeats the last window'; wall-1..3 = W1's
  W5  an output before the first step: wall.tec holds 0 in every cell, the notice once
  W6  W1 three times at 5 threads: every wall file, both binary exit files and every population file byte for byte
      W1's (one thread); the three parcels in cell (1, 1) make every order of their deposits other than slot order
      a sum of other bits
  W7  steps of 1e-4 at odd and 8e-5 at even global steps, the run's clock from 0.37 s (set_time): W1 and W2 on its
      windows (durations 4.6e-4, 4.4e-4, 4.6e-4, 4.4e-4 s, not 5 times a step); the population written after each
      output holds the closed window's duration, the sum of its steps (1e-14 relative)

Usage: check.py <stepdrive> [--no-run]   (--no-run: judge the directories already in OUTPUT/)
"""
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import igloo_particles as ipf  # noqa: E402
import step_tools as st  # noqa: E402
import ta_outputs as ta  # noqa: E402
import walltec  # noqa: E402

DT, DT2, T0 = 1.0e-4, 8.0e-5, 0.37
BOX, H, NY, NZ = (0.15, 0.05, 0.05), 0.01, 5, 5
AREA = H * H
MATS, RHO = ["A", "B"], {"A": 2950.0, "B": 1000.0}
NAMES = ["g-A", "g-B", "g-ero", "rdot"]
WINDOWS = [(1, 5, "-1"), (6, 10, "-2"), (11, 15, "-3"), (16, 20, "")]
NOTICE = " [IGLOO] wall window without a step: wall%s repeats the last window"
THREAD_RUNS = ("W6-1", "W6-2", "W6-3")


def leg(drv, args, tag, threads, fails):
    for f in os.listdir("OUTPUT"):
        if os.path.isfile(os.path.join("OUTPUT", f)):
            os.remove(os.path.join("OUTPUT", f))
    st.run(drv, args, tag, threads=threads, fails=fails)
    dst = os.path.join("OUTPUT", tag)
    os.makedirs(dst, exist_ok=True)
    for f in os.listdir("OUTPUT"):
        if os.path.isfile(os.path.join("OUTPUT", f)):
            shutil.move(os.path.join("OUTPUT", f), os.path.join(dst, f))


def zone(path):
    if not os.path.isfile(path):
        return None
    w = walltec.read(path)
    zs = [z for z in w["zones"] if z["title"] == "B1F2"]
    return zs[0] if len(zs) == 1 else None


def same(a, b):
    return os.path.isfile(a) and os.path.isfile(b) and open(a, "rb").read() == open(b, "rb").read()


def text(path):
    return open(path).read() if os.path.isfile(path) else ""


def windows(d, label, dts, t0, models, consts, fails):
    """W1 and W2 on the four windows of the run in OUTPUT/<d>/ (steps dts from clock t0): the cell values against the
    oracle, the masses against the run's binary exit records; returns {(mat, j, k): sum of g x duration}."""
    parcels = ta.step(ta.read_pop(os.path.join(HERE, "pop.txt")), dts, 20, BOX, H)
    rows = {}
    for m in MATS:
        p = os.path.join("OUTPUT", d, "outloc-%s.bin" % m)
        rows[m] = ipf.read(p)[1] if os.path.isfile(p) else []
        if not os.path.isfile(p):
            fails.append("%s %s missing" % (label, p))
    log = os.path.join("OUTPUT", d, d + ".log")
    outs = ta.out_times(log) if os.path.isfile(log) else []
    if [o[0] for o in outs] != [5, 10, 15, 20]:
        fails.append("%s: outputs after steps %r, expected [5, 10, 15, 20]" % (label, [o[0] for o in outs]))
        return {}
    tk = [t0] + [o[1] for o in outs]
    integ = {}
    for k, (a, b, tag) in enumerate(WINDOWS):
        exp, span = ta.expected_wall(parcels, a, b, dts, MATS, models, RHO, consts, AREA)
        z = zone(os.path.join("OUTPUT", d, "wall%s.tec" % tag))
        if z is None:
            fails.append("%s wall%s.tec: no zone B1F2" % (label, tag))
            continue
        f1 = ta.compare_wall(z, exp, NAMES, NY, NZ, "%s wall%s" % (label, tag))
        fails += f1
        print("  %s window %2d-%2d (wall%s.tec, %.6e s): %d cells hit, %d differences" % (label, a, b, tag, span,
                                                                                          len(exp), len(f1)))
        for m in MATS:
            vals = z["cells"]["g-" + m]
            got = {}
            for r in rows[m]:
                if int(r["bc"]) == 301 and tk[k] < r["time"] <= tk[k + 1]:
                    c = (int(r["Y"] // H) + 1, int(r["Z"] // H) + 1)
                    got[c] = got.get(c, 0.0) + float(r["M"])
            for kk in range(NZ):
                for j in range(NY):
                    c = (j + 1, kk + 1)
                    w = vals[j + NY * kk] * AREA * span
                    e = got.get(c, 0.0)
                    if abs(w - e) > 1.0e-13 * max(abs(e), 1e-300) and not (w == 0.0 and e == 0.0):
                        fails.append("%s (W2) window %d-%d %s cell %r: g x area x duration %r, exit records %r"
                                     % (label, a, b, m, c, w, e))
            for kk in range(NZ):
                for j in range(NY):
                    integ[(m, j, kk)] = integ.get((m, j, kk), 0.0) + vals[j + NY * kk] * span
    return integ


def main():
    fails = []
    drv = sys.argv[1]
    if "--no-run" not in sys.argv:
        leg(drv, ["out", 1, DT, 20, 5, "number", 1, 0, 0, "OUTPUT/full.bin"], "W1", 1, fails)
        leg(drv, ["out", 1, DT, 20, 20, "number", 1, 0, 0, "OUTPUT/one.bin"], "W3", 1, fails)
        leg(drv, ["out", 1, DT, 20, 5, "number", 2, 0, 0, "OUTPUT/z.bin"], "W4", 1, fails)
        leg(drv, ["out", 1, DT, 0, 5, "number", 1, 0, 0, "OUTPUT/s.bin"], "W5", 1, fails)
        for run in THREAD_RUNS:
            leg(drv, ["out", 1, DT, 20, 5, "number", 1, 0, 0, "OUTPUT/full.bin"], run, 5, fails)
        leg(drv, ["out", 1, "%r,%r" % (DT, DT2), 20, 5, "number", 1, 0, 0, "OUTPUT/alt.bin", "-", T0], "W7", 1,
            fails)
    models, oka, ng, rhow = ta.erosion_constants(os.path.join(HERE, "input.ini"))
    consts = (oka, ng, rhow)
    integ = windows("W1", "W1", [DT] * 20, 0.0, models, consts, fails)
    z3 = zone(os.path.join("OUTPUT", "W3", "wall.tec"))
    span20 = ta.window_span(DT, 20)
    if z3 is None:
        fails.append("W3 wall.tec: no zone B1F2")
    else:
        for (m, j, kk), v in integ.items():
            w = z3["cells"]["g-" + m][j + NY * kk] * span20
            if abs(w - v) > 1.0e-13 * max(abs(v), 1e-300) and not (w == 0.0 and v == 0.0):
                fails.append("W3 %s cell (%d, %d): one window %r, four windows %r" % (m, j + 1, kk + 1, w, v))
    d4 = os.path.join("OUTPUT", "W4")
    if not same(os.path.join(d4, "wall.tec"), os.path.join(d4, "wall-4.tec")):
        fails.append("W4 wall.tec differs from wall-4.tec (a window without a step)")
    for a, b, tag in WINDOWS[:3]:
        if not same(os.path.join(d4, "wall%s.tec" % tag), os.path.join("OUTPUT", "W1", "wall%s.tec" % tag)):
            fails.append("W4 wall%s.tec differs from W1's" % tag)
    n4 = text(os.path.join(d4, "W4.out")).splitlines().count(NOTICE % "")
    if n4 != 1:
        fails.append("W4 %d notices of a window without a step, expected 1" % n4)
    z5 = zone(os.path.join("OUTPUT", "W5", "wall.tec"))
    if z5 is None or any(v != 0.0 for n in NAMES for v in z5["cells"][n]):
        fails.append("W5 the wall file of an output before the first step is not 0 everywhere")
    if text(os.path.join("OUTPUT", "W5", "W5.out")).splitlines().count(NOTICE % "") != 1:
        fails.append("W5 the notice of a window without a step is not printed once")
    for f in sorted(os.listdir(os.path.join("OUTPUT", "W1"))):
        if f.startswith("wall") or f.startswith("outloc-") or f.startswith("popout") or f == "full.bin":
            a = open(os.path.join("OUTPUT", "W1", f), "rb").read()
            for run in THREAD_RUNS:
                p6 = os.path.join("OUTPUT", run, f)
                if not os.path.isfile(p6) or open(p6, "rb").read() != a:
                    fails.append("W6 %s at 5 threads (%s) differs from one thread" % (f, run))
    dts7 = ta.alternating(DT, DT2, 20)
    windows("W7", "W7", dts7, T0, models, consts, fails)
    for k, (a, b, tag) in enumerate(WINDOWS):
        p = os.path.join("OUTPUT", "W7", "popout%s.bin" % tag)
        w = st.decode_window(p) if os.path.isfile(p) else None
        want = ta.window_span(dts7[a - 1:b], b - a + 1)
        if w is None:
            fails.append("W7 %s: no population file with a wall window" % p)
        elif w["span"] != 0.0 or abs(w["last_span"] - want) > 1.0e-14 * want:
            fails.append("W7 popout%s.bin: open window %r s, closed one %r s, expected 0 and %r" % (
                tag, w["span"], w["last_span"], want))
    if fails:
        for f in fails[:40]:
            print("[FAIL] " + f)
        print("[FAIL] %d failures" % len(fails))
        sys.exit(1)
    print("[PASS] step-wall: window-averaged wall rates, conserved against the exit records, thread-independent")


main()

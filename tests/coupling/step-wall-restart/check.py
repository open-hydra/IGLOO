#!/usr/bin/env python3
"""step-wall-restart: the open wall window through a binary population file (version 2), stepdrive out.

Deck and input.ini: ../step-wall's (15 wall impacts, windows of steps 1-5, 6-10, 11-15, 16-20; window 3 holds
parcel 7 at step 11, parcel 8 and parcels 16-18 at step 12 (A) and parcel 9 at step 14 (B)). 1 stage, dt 1e-4, one
thread. A window's duration is the sum of its steps; the driver reads dt with the Fortran runtime's list-directed
READ, so the durations stored in a population file are compared to 1e-14 relative, not bit for bit.
  R1  20 steps, outputs after 5, 10, 15 (tags -1, -2, -3) and the run's last write (untagged): the reference
  R2  12 steps, outputs after 5 and 10, no last write (a run killed after its population): wall-1, wall-2 = R1's;
      half12.bin version 2, its open window 2 steps long with parcels 7, 8 and 16-18 (M to 1e-13, M E to 1e-12
      relative), its last window R1's window 2
  R3  R2 continued from half12.bin (global steps 13-20, outputs after 15 and 20, the exit files of R2 appended to):
      wall-3, wall, outloc-A.bin, outloc-B.bin and the final population = R1's, byte for byte
  R4  10 steps, outputs after 5 and the run's last write at 10: its wall = R1's wall-2; half10.bin's open window empty
      (duration 0), its last window R1's window 2
  R5  R4 continued (global steps 11-20): wall-3, wall = R1's
  R6  half12.bin rewritten as version 1 (window cut off), continued as R3: the notice 'holds no wall window' once;
      wall-3 = the oracle's window of steps 13-15 (parcel 9 alone, 1e-12 relative); wall = R1's
  R7  R4's population read back and written out at once (0 steps, the run's last write): wall.tec = R1's wall-2.tec
      byte for byte (the last closed window, read from the file), the notice of a window without a step once
  R8  half12.bin with its wall face's last extent set to 2**30: the continuation refused ('does not fit this run's
      wall faces', exit 1), before any allocation of the file's shape
  R9  half12.bin read by the same deck without [IGLOO-Erosion] (OUTPUT/noero/), 2 steps: the notice 'holds a wall
      window: read past' once, no wall file, its population version 1
  R10 half12.bin with 8 bytes appended: the continuation refused ('holds bytes past its wall window', exit 1)
  R11 the text pop.txt read by read_population (a run from a text population, 5 steps, output after step 5): the
      notice 'holds no wall window: the wall window opens empty here' once, wall-1.tec = R1's byte for byte

Usage: check.py <stepdrive> [--no-run]   (--no-run: judge the directories already in OUTPUT/)
"""
import os
import shutil
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import step_tools as st  # noqa: E402
import ta_outputs as ta  # noqa: E402
import walltec  # noqa: E402

DT, BOX, H, NY, NZ = 1.0e-4, (0.15, 0.05, 0.05), 0.01, 5, 5
AREA = H * H
MATS, RHO = ["A", "B"], {"A": 2950.0, "B": 1000.0}
NAMES = ["g-A", "g-B", "g-ero", "rdot"]


def leg(drv, args, tag, fails, restore=(), expect_rc=0):
    """The driver on an OUTPUT/ holding only the files `restore` names ((leg, file) pairs); its files to OUTPUT/<tag>/."""
    for f in os.listdir("OUTPUT"):
        if os.path.isfile(os.path.join("OUTPUT", f)):
            os.remove(os.path.join("OUTPUT", f))
    for src, f in restore:
        shutil.copy(os.path.join("OUTPUT", src, f), os.path.join("OUTPUT", f))
    rc = st.run(drv, args, tag, threads=1, expect_rc=expect_rc, fails=fails)[0]
    open(os.path.join("OUTPUT", tag + ".rc"), "w").write("%d\n" % rc)
    dst = os.path.join("OUTPUT", tag)
    os.makedirs(dst, exist_ok=True)
    for f in os.listdir("OUTPUT"):
        if os.path.isfile(os.path.join("OUTPUT", f)):
            shutil.move(os.path.join("OUTPUT", f), os.path.join(dst, f))


def same(a, b):
    pa, pb = os.path.join("OUTPUT", *a), os.path.join("OUTPUT", *b)
    return os.path.isfile(pa) and os.path.isfile(pb) and open(pa, "rb").read() == open(pb, "rb").read()


def to_version1(src, dst):
    """A version-2 population file without its wall window, its version field 1 (a version-1 file: copied)."""
    b = open(src, "rb").read()
    w = st.decode_window(src)
    if w is None:
        open(dst, "wb").write(b)
        return
    tail = 28 + sum(24 + 16 * len(f["acc"]) for f in w["faces"])
    open(dst, "wb").write(b[:8] + (1).to_bytes(4, "little") + b[12:len(b) - tail])


def window_offset(path):
    """The byte offset of a version-2 population file's wall window (its IGLOOWIN magic)."""
    w = st.decode_window(path)
    return os.path.getsize(path) - 28 - sum(24 + 16 * len(f["acc"]) for f in w["faces"])


def no_erosion_twin(drv, fails):
    """R9: half12.bin read by the same deck without [IGLOO-Erosion], in OUTPUT/noero/."""
    d = os.path.join("OUTPUT", "noero")
    os.makedirs(os.path.join(d, "OUTPUT"), exist_ok=True)
    ini = open(os.path.join(HERE, "input.ini")).read()
    assert "\n[IGLOO-Erosion]" in ini
    open(os.path.join(d, "input.ini"), "w").write(ini[:ini.index("\n[IGLOO-Erosion]") + 1])
    for f in ("INPUT", "pop.txt"):
        if not os.path.lexists(os.path.join(d, f)):
            os.symlink(os.path.realpath(os.path.join(HERE, f)), os.path.join(d, f))
    shutil.copy(os.path.join("OUTPUT", "R2", "half12.bin"), os.path.join(d, "OUTPUT", "half12.bin"))
    here = os.getcwd()
    os.chdir(d)
    st.run(drv, ["out", 1, DT, 2, 5, "number", 0, 12, 2, "OUTPUT/n.bin", "OUTPUT/half12.bin"], "R9", threads=1,
           fails=fails)
    os.chdir(here)


def window_cells(face, mats):
    """{(mat, j, k): (eroded mass, mass)} of a decoded wall face's open window and of its last window."""
    out = ({}, {})
    for q, key in ((0, "acc"), (1, "last")):
        for mi, m in enumerate(mats, 1):
            for k in range(1, NZ + 1):
                for j in range(1, NY + 1):
                    e = face[key][st.acc_at(face, 1, mi, j, k)]
                    M = face[key][st.acc_at(face, 2, mi, j, k)]
                    if e != 0.0 or M != 0.0:
                        out[q][(m, j, k)] = (e, M)
    return out


def expect_cells(parcels, first, last, models, consts):
    out = {}
    for p in parcels:
        if p["fate"] == "flight" or p["fate"][0] != "wall" or not first <= p["fate"][1] <= last:
            continue
        vm = sum(c * c for c in p["v"]) ** 0.5
        al = ta.math.asin(min(1.0, abs(p["v"][0]) / vm))
        M = ta.parcel_mass(p, RHO)
        E = ta.erosion_ratio(models[MATS.index(p["mat"])], vm, al, p["d"], *consts)
        key = (p["mat"],) + tuple(p["fate"][3])
        e0, m0 = out.get(key, (0.0, 0.0))
        out[key] = (e0 + M * E, m0 + M)
    return out


def close(got, want, label, fails):
    if set(got) != set(want):
        fails.append("%s: cells %r, expected %r" % (label, sorted(got), sorted(want)))
        return
    for c in want:
        (ge, gm), (we, wm) = got[c], want[c]
        if abs(gm - wm) > 1.0e-13 * abs(wm) or abs(ge - we) > 1.0e-12 * abs(we):
            fails.append("%s cell %r: (M E, M) %r, expected %r" % (label, c, got[c], want[c]))


def main():
    fails = []
    drv = sys.argv[1]
    if "--no-run" not in sys.argv:
        leg(drv, ["out", 1, DT, 20, 5, "number", 1, 0, 0, "OUTPUT/full.bin"], "R1", fails)
        leg(drv, ["out", 1, DT, 12, 5, "number", 0, 0, 0, "OUTPUT/half12.bin"], "R2", fails)
        keep2 = [("R2", "outloc-A.bin"), ("R2", "outloc-B.bin"), ("R2", "half12.bin")]
        leg(drv, ["out", 1, DT, 8, 5, "number", 1, 12, 2, "OUTPUT/cont12.bin", "OUTPUT/half12.bin"], "R3", fails,
            keep2)
        leg(drv, ["out", 1, DT, 10, 5, "number", 1, 0, 0, "OUTPUT/half10.bin"], "R4", fails)
        leg(drv, ["out", 1, DT, 10, 5, "number", 1, 10, 2, "OUTPUT/cont10.bin", "OUTPUT/half10.bin"], "R5", fails,
            [("R4", "outloc-A.bin"), ("R4", "outloc-B.bin"), ("R4", "half10.bin")])
        to_version1(os.path.join("OUTPUT", "R2", "half12.bin"), os.path.join("OUTPUT", "R2", "half12v1.bin"))
        leg(drv, ["out", 1, DT, 8, 5, "number", 1, 12, 2, "OUTPUT/cont12v1.bin", "OUTPUT/half12v1.bin"], "R6",
            fails, [("R2", "outloc-A.bin"), ("R2", "outloc-B.bin"), ("R2", "half12v1.bin")])
        leg(drv, ["out", 1, DT, 0, 5, "number", 1, 10, 2, "OUTPUT/c7.bin", "OUTPUT/half10.bin"], "R7", fails,
            [("R4", "half10.bin")])
        h12 = os.path.join("OUTPUT", "R2", "half12.bin")
        b = bytearray(open(h12, "rb").read())
        struct.pack_into("<i", b, window_offset(h12) + 48, 2 ** 30)
        open(os.path.join("OUTPUT", "R2", "half12shape.bin"), "wb").write(bytes(b))
        leg(drv, ["out", 1, DT, 1, 5, "number", 0, 12, 2, "OUTPUT/x8.bin", "OUTPUT/half12shape.bin"], "R8", fails,
            [("R2", "half12shape.bin")], expect_rc=None)
        open(os.path.join("OUTPUT", "R2", "half12tail.bin"), "wb").write(open(h12, "rb").read() + bytes(8))
        leg(drv, ["out", 1, DT, 1, 5, "number", 0, 12, 2, "OUTPUT/x10.bin", "OUTPUT/half12tail.bin"], "R10", fails,
            [("R2", "half12tail.bin")], expect_rc=None)
        no_erosion_twin(drv, fails)
        leg(drv, ["out", 1, DT, 5, 5, "number", 0, 0, 0, "OUTPUT/t11.bin", "pop.txt"], "R11", fails)
    parcels = ta.step(ta.read_pop(os.path.join(HERE, "pop.txt")), DT, 20, BOX, H)
    models, oka, ng, rhow = ta.erosion_constants(os.path.join(HERE, "input.ini"))
    consts = (oka, ng, rhow)
    for t in ("-1", "-2"):
        if not same(("R2", "wall%s.tec" % t), ("R1", "wall%s.tec" % t)):
            fails.append("R2 wall%s.tec differs from R1's" % t)
    ver, _, _, w = st.decode_pop(os.path.join("OUTPUT", "R2", "half12.bin"), window=True)
    if ver != 2 or w is None or len(w["faces"]) != 1:
        fails.append("R2 half12.bin: version %r, window %r (expected version 2, one wall face)" % (ver, w is not None))
    else:
        s2, s5 = ta.window_span(DT, 2), ta.window_span(DT, 5)
        if abs(w["span"] - s2) > 1.0e-14 * s2 or abs(w["last_span"] - s5) > 1.0e-14 * s5:
            fails.append("R2 half12.bin: durations %r, %r, expected %r, %r" % (w["span"], w["last_span"], s2, s5))
        now, last = window_cells(w["faces"][0], MATS)
        close(now, expect_cells(parcels, 11, 12, models, consts), "R2 open window", fails)
        close(last, expect_cells(parcels, 6, 10, models, consts), "R2 last window", fails)
    for f in ("wall-3.tec", "wall.tec", "outloc-A.bin", "outloc-B.bin"):
        if not same(("R3", f), ("R1", f)):
            fails.append("R3 %s differs from R1's" % f)
    if not same(("R3", "cont12.bin"), ("R1", "full.bin")):
        fails.append("R3 the final population differs from R1's")
    if not same(("R4", "wall.tec"), ("R1", "wall-2.tec")):
        fails.append("R4 wall.tec differs from R1's wall-2.tec")
    w = st.decode_window(os.path.join("OUTPUT", "R4", "half10.bin"))
    if w is None or w["span"] != 0.0 or any(v != 0.0 for f in w["faces"] for v in f["acc"]):
        fails.append("R4 half10.bin: the open window is not empty")
    else:
        close(window_cells(w["faces"][0], MATS)[1], expect_cells(parcels, 6, 10, models, consts),
              "R4 last window", fails)
    for f in ("wall-3.tec", "wall.tec"):
        if not same(("R5", f), ("R1", f)):
            fails.append("R5 %s differs from R1's" % f)
    p6 = os.path.join("OUTPUT", "R6", "R6.out")
    out6 = open(p6).read() if os.path.isfile(p6) else ""
    n6 = out6.count("holds no wall window: the wall window opens empty here")
    if n6 != 1:
        fails.append("R6 %d notices of a population without a wall window, expected 1" % n6)
    exp, span = ta.expected_wall(parcels, 13, 15, DT, MATS, models, RHO, consts, AREA)
    z = [z for z in walltec.read(os.path.join("OUTPUT", "R6", "wall-3.tec"))["zones"] if z["title"] == "B1F2"]
    if len(z) != 1:
        fails.append("R6 wall-3.tec: no zone B1F2")
    else:
        fails += ta.compare_wall(z[0], exp, NAMES, NY, NZ, "R6 wall-3")
    if not same(("R6", "wall.tec"), ("R1", "wall.tec")):
        fails.append("R6 wall.tec differs from R1's")
    if not same(("R7", "wall.tec"), ("R1", "wall-2.tec")):
        fails.append("R7 wall.tec differs from R1's wall-2.tec (the last closed window of the file)")
    p7 = os.path.join("OUTPUT", "R7", "R7.out")
    n7 = (open(p7).read() if os.path.isfile(p7) else "").splitlines().count(
        " [IGLOO] wall window without a step: wall repeats the last window")
    if n7 != 1:
        fails.append("R7 %d notices of a window without a step, expected 1" % n7)
    for r, why in (("R8", "does not fit this run's wall faces"), ("R10", "holds bytes past its wall window")):
        po, prc = os.path.join("OUTPUT", r, r + ".out"), os.path.join("OUTPUT", r, r + ".rc")
        rc = int(open(prc).read()) if os.path.isfile(prc) else None
        out = open(po).read() if os.path.isfile(po) else ""
        print("  %s exit %r, refusal %s" % (r, rc, why in out))
        if rc != 1 or why not in out:
            fails.append("%s: exit %r, '%s' %s (expected exit 1 and the refusal)" % (
                r, rc, why, "printed" if why in out else "not printed"))
    p11 = os.path.join("OUTPUT", "R11", "R11.out")
    n11 = (open(p11).read() if os.path.isfile(p11) else "").count("holds no wall window: the wall window opens empty here")
    print("  R11 %d notice(s) of a read without a window" % n11)
    if n11 != 1:
        fails.append("R11 %d notices of a text population read without a wall window, expected 1" % n11)
    if not same(("R11", "wall-1.tec"), ("R1", "wall-1.tec")):
        fails.append("R11 wall-1.tec differs from R1's")
    d9 = os.path.join("OUTPUT", "noero", "OUTPUT")
    out9 = open(os.path.join(d9, "R9.out")).read() if os.path.isfile(os.path.join(d9, "R9.out")) else ""
    n9 = out9.count("holds a wall window: read past")
    walls9 = [f for f in os.listdir(d9) if f.startswith("wall")] if os.path.isdir(d9) else []
    ver9 = st.decode_pop(os.path.join(d9, "n.bin"))[0] if os.path.isfile(os.path.join(d9, "n.bin")) else None
    print("  R9 %d notice(s) of a window read past, wall files %r, population version %r" % (n9, walls9, ver9))
    if n9 != 1 or walls9 or ver9 != 1:
        fails.append("R9 without [IGLOO-Erosion]: %d notices (expected 1), wall files %r, population version %r"
                     % (n9, walls9, ver9))
    if fails:
        for f in fails[:40]:
            print("[FAIL] " + f)
        print("[FAIL] %d failures" % len(fails))
        sys.exit(1)
    print("[PASS] step-wall-restart: the wall window through the population file, inside a window and at its end")


main()

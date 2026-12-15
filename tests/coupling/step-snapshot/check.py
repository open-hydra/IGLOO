#!/usr/bin/env python3
"""step-snapshot: the snapshot of the parcels in flight at every output of a time-accurate run (stepdrive out).

Deck: erosion/wall-flux's INPUT (15 x 5 x 5 cells of 0.01 m, face x = 0.15 coded 301, the others 400; A in two
groups, B in one), NoDrag and NoHeat, the 15 parcels of pop.txt: 12 reach the wall at known steps, one leaves through
y = 0.05 at step 8, two stay in flight. 20 steps of 1e-4 s with 1 stage, an output after every 5th step (tags -1,
-2, -3, then the run's last write untagged), each output followed by the population (OUTPUT/popout<tag>.bin).
  S1  text, one thread: per output and material, snapshot-<mat><tag>.dat holds the parcels in flight of
      popout<tag>.bin, group by group in slot order, each value within half a unit of its last printed digit; and
      the closed form: the parcels of pop.txt not ended by that step, x0 + dt v summed step by step, v, T = 600,
      d, N, ID (file order within a group), time = the run's clock (from 0: the sum of the steps)
  S2  binary (OUTPUT/bin/: this input.ini with particle-format = binary): snapshot-<mat><tag>.bin against
      popout<tag>.bin exactly (U, V, W to 1e-15 and T to 1e-14 relative: the population holds M v and the energy);
      scripts/igloo_particles.py --to-tec gives S1's text file
  S3  an output before the first step (0 steps): the population of pop.txt, time 0
  S4  S1 at 5 threads: every snapshot file byte for byte S1's
  S5  S1 with the run's clock from 0.37 s (set_time): the closed form with time = 0.37 + the sum of the steps, the
      population file of each output at that time (1e-14 relative): the simulation time, not the parcels' age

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

DT, NSTEPS, EVERY, T0 = 1.0e-4, 20, 5, 0.37
BOX, H, CP = (0.15, 0.05, 0.05), 0.01, 1250.0
MATS = ("A", "B")
OUTS = [(5, "-1"), (10, "-2"), (15, "-3"), (20, "")]


def twin(name, key):
    """OUTPUT/<name>/: this case with `key` added to [IGLOO-IO]."""
    d = os.path.join("OUTPUT", name)
    os.makedirs(os.path.join(d, "OUTPUT"), exist_ok=True)
    ini = open(os.path.join(HERE, "input.ini")).read()
    assert "[IGLOO-IO]\n" in ini
    open(os.path.join(d, "input.ini"), "w").write(ini.replace("[IGLOO-IO]\n", "[IGLOO-IO]\n" + key + "\n", 1))
    for f in ("INPUT", "pop.txt"):
        if not os.path.lexists(os.path.join(d, f)):
            os.symlink(os.path.realpath(os.path.join(HERE, f)), os.path.join(d, f))
    return d


def leg(drv, d, args, tag, threads, fails):
    """The driver in directory d (its OUTPUT/ emptied first); its OUTPUT/ files moved to OUTPUT/<tag>/."""
    here = os.getcwd()
    os.chdir(d)
    for f in os.listdir("OUTPUT"):
        if os.path.isfile(os.path.join("OUTPUT", f)):
            os.remove(os.path.join("OUTPUT", f))
    st.run(drv, args, tag, threads=threads, fails=fails)
    os.chdir(here)
    dst = os.path.join("OUTPUT", tag)
    os.makedirs(dst, exist_ok=True)
    for f in os.listdir(os.path.join(d, "OUTPUT")):
        src = os.path.join(d, "OUTPUT", f)
        if os.path.isfile(src):
            shutil.move(src, os.path.join(dst, f))


def main():
    fails = []
    drv = sys.argv[1]
    parcels = ta.step(ta.read_pop(os.path.join(HERE, "pop.txt")), DT, NSTEPS, BOX, H)
    out = ["out", 1, DT, NSTEPS, EVERY, "number", 1, 0, 0, "OUTPUT/end.bin"]
    if "--no-run" not in sys.argv:
        leg(drv, ".", out, "S1", 1, fails)
        leg(drv, twin("bin", "particle-format = binary"), out, "S2", 1, fails)
        leg(drv, ".", ["out", 1, DT, 0, EVERY, "number", 1, 0, 0, "OUTPUT/start.bin"], "S3", 1, fails)
        leg(drv, ".", out, "S4", 5, fails)
        leg(drv, ".", out[:-1] + ["OUTPUT/t0.bin", "-", T0], "S5", 1, fails)
    need = [os.path.join("OUTPUT", leg, "%s%s%s" % (k, m, x)) for leg, k, x in
            (("S1", "snapshot-", ".dat"), ("S2", "snapshot-", ".bin"), ("S4", "snapshot-", ".dat"),
             ("S5", "snapshot-", ".dat"))
            for m in MATS] + [os.path.join("OUTPUT", leg, "popout.bin") for leg in ("S1", "S2")]
    missing = [p for p in need if not os.path.isfile(p)]
    for s, tag in OUTS:
        for lg in ("S1", "S2", "S4", "S5"):
            for mat in MATS:
                p = os.path.join("OUTPUT", lg, "snapshot-%s%s.%s" % (mat, tag, "bin" if lg == "S2" else "dat"))
                if not os.path.isfile(p):
                    missing.append(p)
    if missing:
        for p in sorted(set(missing)):
            print("[FAIL] missing " + p)
        sys.exit(1)
    for s, tag in OUTS:
        t = 0.0
        for _ in range(s):
            t += DT
        _, _, mats = st.decode_pop(os.path.join("OUTPUT", "S1", "popout%s.bin" % tag))
        _, _, matsb = st.decode_pop(os.path.join("OUTPUT", "S2", "popout%s.bin" % tag))
        for mat in MATS:
            live = ta.pop_live(mats, mat, CP)
            ref = {g: [d for _, d in rows] for g, rows in live.items()}
            names, groups = ta.read_snapshot_text(os.path.join("OUTPUT", "S1", "snapshot-%s%s.dat" % (mat, tag)))
            if names != ["X", "Y", "Z", "U", "V", "W", "T", "d<sub>p", "N", "ID", "time"]:
                fails.append("S1 %s%s: columns %r" % (mat, tag, names))
            fails += ta.compare_text(groups, ref, "S1 %s%s vs popout" % (mat, tag))
            closed = {}
            for g in sorted(ref):
                closed[g] = [dict(x=pos, v=p["v"], T=p["T"], d=p["d"], N=p["N"], ID=p["ID"], time=t)
                             for p, pos in ta.live_at(parcels, s) if p["mat"] == mat and p["g"] == g]
            fails += ta.compare_text(groups, closed, "S1 %s%s vs the closed form" % (mat, tag))
            head, bgroups = ta.read_snapshot_bin(os.path.join("OUTPUT", "S2", "snapshot-%s%s.bin" % (mat, tag)))
            liveb = ta.pop_live(matsb, mat, CP)
            for g, rows in liveb.items():
                got = bgroups.get(g, [])
                if len(got) != len(rows):
                    fails.append("S2 %s%s group %d: %d rows, expected %d" % (mat, tag, g, len(got), len(rows)))
                    continue
                for r, (_, w) in zip(got, rows):
                    want = ta.values(w)
                    have = [r[n] for n in ("X", "Y", "Z", "U", "V", "W", "T", "d_p", "N", "ID", "time")]
                    for n, a, b in zip(ta.SNAP_COLS, have, want):
                        # the population holds M v and M (h + |v|^2/2): v and T come back through a division
                        tol = {"T": 1.0e-14, "U": 1.0e-15, "V": 1.0e-15, "W": 1.0e-15}.get(n, 0.0) * abs(b)
                        if abs(float(a) - b) > tol:
                            fails.append("S2 %s%s ID %d: %s %r, expected %r" % (mat, tag, w["ID"], n, a, b))
            hb, rows = ipf.read(os.path.join("OUTPUT", "S2", "snapshot-%s%s.bin" % (mat, tag)))
            conv = os.path.join("OUTPUT", "S2", "snapshot-%s%s.from-bin.dat" % (mat, tag))
            ipf.to_tec(hb, rows, conv)
            if open(conv, "rb").read() != open(os.path.join("OUTPUT", "S1", "snapshot-%s%s.dat" % (mat, tag)),
                                               "rb").read():
                fails.append("S2 %s%s: the converted binary snapshot differs from the text one" % (mat, tag))
            a = open(os.path.join("OUTPUT", "S1", "snapshot-%s%s.dat" % (mat, tag)), "rb").read()
            b = open(os.path.join("OUTPUT", "S4", "snapshot-%s%s.dat" % (mat, tag)), "rb").read()
            if a != b:
                fails.append("S4 %s%s: the snapshot at 5 threads differs from the one at 1" % (mat, tag))
            names, groups5 = ta.read_snapshot_text(os.path.join("OUTPUT", "S5", "snapshot-%s%s.dat" % (mat, tag)))
            closed5 = {g: [dict(r, time=T0 + t) for r in rows] for g, rows in closed.items()}
            fails += ta.compare_text(groups5, closed5, "S5 %s%s vs the closed form" % (mat, tag))
        _, t5, _ = st.decode_pop(os.path.join("OUTPUT", "S5", "popout%s.bin" % tag))
        if abs(t5 - (T0 + t)) > 1.0e-14 * (T0 + t):
            fails.append("S5 popout%s.bin: time %r, expected %r" % (tag, t5, T0 + t))
        print("  output after step %2d, tag %-3r: %d parcels in flight" % (s, tag, len(ta.live_at(parcels, s))))
    for mat in MATS:
        names, groups = ta.read_snapshot_text(os.path.join("OUTPUT", "S3", "snapshot-%s.dat" % mat))
        start = {}
        for p in parcels:
            if p["mat"] == mat:
                start.setdefault(p["g"], []).append(dict(x=p["x"], v=p["v"], T=p["T"], d=p["d"], N=p["N"],
                                                         ID=p["ID"], time=0.0))
        fails += ta.compare_text(groups, start, "S3 %s" % mat)
    if fails:
        for f in fails[:40]:
            print("[FAIL] " + f)
        print("[FAIL] %d failures" % len(fails))
        sys.exit(1)
    print("[PASS] step-snapshot: the parcels in flight at every output, text and binary, as the population holds them")


main()

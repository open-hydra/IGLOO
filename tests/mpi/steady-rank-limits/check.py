#!/usr/bin/env python3
"""mpi-steady-rank-limits: the two bounds of steady block mode's record word (group + 1024 segment), at the boundary.

    check.py <mpiexec> <numproc-flag> <blocksweep> groups|faces

G  groups: tools/make_box_case.py --blocks 2 --nx 4 --ny 1 --nz 1 --families F (one inlet cell per group; family c of
   radius c rp), standard/drag-stokes's input.ini with `mollify = off`, 2 sweeps.
   Each inlet record's loading (its first field) is set to 1e-6: the generator's KRHO/c over 1023 families would sum
   above 1, which the reader refuses.
   G1/G2 F = 1023 at 1 rank and at 2 ranks (map 0,1): sweep 2 at 2 ranks equals the 1-rank sweep by the conv rules
   (tools/steady_rank.py); sweep 1 differs. G1's exit file holds one zone per group, titled `Mat A Group<g>`, g = 1
   to 1023 each once (the groups past 999 printed whole).
   G3 F = 1024 at 2 ranks: the run stops, 'IGLOO: block mode: a material with more than 1023 groups', no file of
   sweep 1. A G3 that runs is compared with a 1-rank run of F = 1024 (G4) and the comparison printed on its own line.
C  rank faces, at the boundary without the walk there: the driver presets the hand-over count (blocksweep
   --seg-start P: after sweep 1 the arrival resumes as its P-th piece); 1023 real crossings are not run. The box
   --nx 4 --ny 1 --nz 1 --no-inlet --periodic-x (map 0,1: the joint at x = Lx/2 and the 201 wrap at x = Lx are both
   rank faces), infrastructure/db-injection's input.ini with one database parcel at x = 0.0137 m, 100 m/s along x,
   no drag and no heat, out-traj, out-scatter and out-injection off, time-end half way between its 3rd and 4th
   crossing (path 0.0613 + 0.075 (k - 1) m, k = 1, 2, ...), 5 sweeps.
   C1 one rank, one sweep: the reference. C2 2 ranks, P = 1021: the crossings 2 and 3 take the count to 1023, the
   run goes on; sweeps 4 and 5's exit and snapshot files (they print no count) are the 1-rank files byte for byte,
   sweep 3's snapshot is not; each rank's preset line, 1 arrival in all. C3 2 ranks, P = 1022: the 3rd crossing
   would make the 1024th piece: the run stops in sweep 4, 'IGLOO: block mode: a parcel crossed more than 1023 rank
   faces', sweep 3's exit file written, sweep 4's not. A C3 that runs is compared with C1 (C4), printed on its own
   line.
Each leg prints its wall time (time.monotonic)."""
import os
import shutil
import subprocess
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402
import steady_rank as sr  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
GROUPS = "IGLOO: block mode: a material with more than 1023 groups"
FACES = "IGLOO: block mode: a parcel crossed more than 1023 rank faces"
U0, X0, LX = 100.0, 0.0137, 0.15
PRESET = "hand-over count set to"


def t_end(k):
    """Time-end half way between the k-th and the (k+1)-th crossing (one every Lx/2 of path)."""
    return (LX / 2 - X0 + 0.5 * LX * (k - 0.5)) / U0


def deck_groups(dd, F):
    shutil.rmtree(dd, ignore_errors=True)
    os.makedirs(os.path.join(dd, "OUTPUT"))
    subprocess.check_call([sys.executable, "-B", os.path.join(sr.TOOLS, "make_box_case.py"), os.path.join(dd, "INPUT"),
                           "--blocks", "2", "--nx", "4", "--ny", "1", "--nz", "1", "--families", str(F)],
                          stdout=subprocess.DEVNULL)
    bc = os.path.join(dd, "INPUT", "bc.txt")
    out, inlet, n = [], False, 0
    for line in open(bc):
        w = line.split()
        if inlet:
            line = line.replace(w[0], "1.000000E-06", 1)
            n += 1
        inlet = len(w) == 6 and all(t.lstrip("-").isdigit() for t in w) and w[5] == "401"
        out.append(line)
    if n != F:
        raise SystemExit("[FAIL] deck_groups: %d inlet records, expected %d" % (n, F))
    open(bc, "w").write("".join(out))
    shutil.copy(os.path.join(sr.TESTS, "standard", "drag-stokes", "INPUT", "properties.dat"), os.path.join(dd, "INPUT"))
    ini = open(os.path.join(sr.TESTS, "standard", "drag-stokes", "input.ini")).read()
    a = "gas-order    = 1\n"
    if ini.count(a) != 1:
        raise SystemExit("[FAIL] drag-stokes's input.ini lacks %r" % a)
    open(os.path.join(dd, "input.ini"), "w").write(ini.replace(a, a + "mollify      = off\n"))


def deck_faces(dd, tend):
    shutil.rmtree(dd, ignore_errors=True)
    os.makedirs(os.path.join(dd, "OUTPUT"))
    subprocess.check_call([sys.executable, "-B", os.path.join(sr.TOOLS, "make_box_case.py"), os.path.join(dd, "INPUT"),
                           "--blocks", "2", "--nx", "4", "--ny", "1", "--nz", "1", "--no-inlet", "--periodic-x"],
                          stdout=subprocess.DEVNULL)
    for f in ("phase.txt", "properties.dat"):
        shutil.copy(os.path.join(sr.TESTS, "infrastructure", "db-injection", "INPUT", f), os.path.join(dd, "INPUT"))
    ini = open(os.path.join(sr.TESTS, "infrastructure", "db-injection", "input.ini")).read()
    for a, b in (("drag          = Stokes\n", "drag          = NoDrag\n"),
                 ("heat-transfer = Ranz-Marshall\n", "heat-transfer = NoHeat\n"),
                 ("x     = 0.01 0.01 0.01 0.01 0.01\n", "x     = %r\n" % X0),
                 ("y     = 0.005 0.015 0.025 0.035 0.045\n", "y     = 0.0237\n"),
                 ("z     = 0.025\n", "z     = 0.0237\n"), ("up    = 1.0\n", "up    = %r\n" % U0),
                 ("out-file    = S\n", "out-file    = S\nout-traj    = off\nout-scatter = off\nout-injection = off\n")):
        if ini.count(a) != 1:
            raise SystemExit("[FAIL] db-injection's input.ini holds %r %d times" % (a, ini.count(a)))
        ini = ini.replace(a, b)
    open(os.path.join(dd, "input.ini"), "w").write(ini + "[IGLOO-Parameters]\ntime-end = %r\n" % tend)


def run(mpiexec, flag, drv, dd, n, sweeps, extra=()):
    t0 = time.monotonic()
    args = [drv] + (["--owner", "0,1"] if n > 1 else []) + ["--gas", "INPUT/solfile.tec", "--sweeps", str(sweeps)] + \
        list(extra)
    rc, text = block_run.launch(mpiexec, flag, n if n > 1 else 0, args, dd, "run", timeout=300)
    return dict(dir=dd, rc=rc, text=text, n=n, wall=time.monotonic() - t0)


def last_line(lg):
    """The run's own stop line (block_run.stop_line)."""
    return block_run.stop_line(lg["text"])


def same_end(a, b, sa, sb):
    """The exit and snapshot files of sweep sa of a and sweep sb of b: [(name, equal)]."""
    out = []
    for kind in ("outloc", "snapshot"):
        fa = os.path.join(a["dir"], "OUTPUT", "%s-A%s.dat" % (kind, sr.sweep_tag(sa)))
        fb = os.path.join(b["dir"], "OUTPUT", "%s-A%s.dat" % (kind, sr.sweep_tag(sb)))
        out.append((kind, os.path.isfile(fa) and os.path.isfile(fb) and sr.same_bytes(fa, fb)))
    return out


def groups(argv, root, fails):
    mpiexec, flag, drv = argv
    legs = {}
    for tag, F, n in (("G1", 1023, 1), ("G2", 1023, 2), ("G3", 1024, 2)):
        dd = os.path.join(root, tag)
        deck_groups(dd, F)
        legs[tag] = run(mpiexec, flag, drv, dd, n, 2)
        lg = legs[tag]
        print("  %s: %d groups at %d rank(s): exit %s, witness %s, %.1f s" % (tag, F, n, lg["rc"],
                                                                         block_run.witness(lg["text"], n), lg["wall"]))
    g1, g2, g3 = legs["G1"], legs["G2"], legs["G3"]
    if g1["rc"] == 0:
        ex = os.path.join(g1["dir"], "OUTPUT", "outloc-A%s.dat" % sr.sweep_tag(2))
        titles = [ln.split('"')[1] for ln in open(ex) if ln.lstrip().upper().startswith("ZONE")]
        nums = sorted(int(t.split("Group")[1]) for t in titles if t.split("Group")[1].strip().isdigit())
        print("  G1 exit file: %d zone titles, groups %s to %s, '***' in %d" %
              (len(titles), nums[0] if nums else None, nums[-1] if nums else None, sum("*" in t for t in titles)))
        if nums != list(range(1, 1024)) or len(titles) != 1023:
            fails.append("G1: the exit file's zone titles do not name groups 1 to 1023 once each (%d titles, %d read)" %
                         (len(titles), len(nums)))
    if g1["rc"] != 0 or g2["rc"] != 0 or not block_run.witness(g2["text"], 2):
        fails.append("G1/G2: exit %s / %s: %s | %s" % (g1["rc"], g2["rc"], last_line(g1), last_line(g2)))
    else:
        for s in (1, 2):
            bad, _, sa = sr.differing(g1, g2, s)
            print("  G2 sweep %d: %d of %d particle files differ from the 1-rank sweep" % (s, len(bad), len(sa)))
            if s == 1 and not bad:
                fails.append("G2 sweep 1 equals the 1-rank sweep: nothing was handed over")
            if s == 2 and (bad or len(sa) < 4):
                fails.append("G2 sweep 2: %d files, %r differ from the 1-rank sweep" % (len(sa), bad[:4]))
    nmsg = g3["text"].count(GROUPS)
    out1 = os.path.isfile(os.path.join(g3["dir"], "OUTPUT", "outloc-A.dat"))
    print("  G3: 1024 groups at 2 ranks: exit %s, %r on %d rank(s), sweep 1's exit file written %s" %
          (g3["rc"], GROUPS, nmsg, out1))
    if g3["rc"] == 0 or nmsg < 1 or out1:
        fails.append("G3: 1024 groups at 2 ranks: exit %s, the refusal %d times, sweep 1 written %s" %
                     (g3["rc"], nmsg, out1))
    if g3["rc"] == 0:
        dd = os.path.join(root, "G4")
        deck_groups(dd, 1024)
        g4 = run(mpiexec, flag, drv, dd, 1, 2)
        bad, _, sa = sr.differing(g4, g3, 2) if g4["rc"] == 0 else (["(the 1-rank run exited %s)" % g4["rc"]], [], {})
        print("  G4: the 2-rank run of 1024 groups against the 1-rank run, sweep 2: %d of %d files differ %r" %
              (len(bad), len(sa), bad[:4]))
        fails.append("G4: without the refusal, 1024 groups at 2 ranks: %d of %d files of sweep 2 differ from the "
                     "1-rank run" % (len(bad), len(sa)))


def faces(argv, root, fails):
    mpiexec, flag, drv = argv
    tend = t_end(3)
    legs = {}
    for tag, n, sw, pre in (("C1", 1, 1, None), ("C2", 2, 5, 1021), ("C3", 2, 5, 1022)):
        dd = os.path.join(root, tag)
        deck_faces(dd, tend)
        legs[tag] = run(mpiexec, flag, drv, dd, n, sw, ["--seg-start", str(pre)] if pre else ())
        lg = legs[tag]
        print("  %s: time-end %.6f s, %d rank(s), %d sweeps, preset %s: exit %s, witness %s, %.1f s" %
              (tag, tend, n, sw, pre, lg["rc"], block_run.witness(lg["text"], n), lg["wall"]))
    c1, c2, c3 = legs["C1"], legs["C2"], legs["C3"]
    for lg in (c2, c3):
        pl = [ln for ln in lg["text"].splitlines() if PRESET in ln]
        narr = sum(int(ln.split()[-1]) for ln in pl)
        print("  %s: %d preset lines, %d arrivals preset" % ("C2" if lg is c2 else "C3", len(pl), narr))
        if len(pl) != 2 or narr != 1:
            fails.append("%s: %d preset lines, %d arrivals (want one line per rank, 1 arrival)" %
                         ("C2" if lg is c2 else "C3", len(pl), narr))
    if c1["rc"] != 0 or c2["rc"] != 0 or not block_run.witness(c2["text"], 2):
        fails.append("C1/C2: exit %s / %s: %s | %s" % (c1["rc"], c2["rc"], last_line(c1), last_line(c2)))
    else:
        wit = [ln for ln in c2["text"].splitlines() if "parcels handed over" in ln]
        for s in (3, 4, 5):
            eq = same_end(c1, c2, 1, s)
            print("  C2 sweep %d: %s" % (s, ", ".join("%s %s" % (k, "byte for byte the 1-rank file" if e else "differs")
                                                     for k, e in eq)))
            if s > 3 and not all(e for _, e in eq):
                fails.append("C2 sweep %d: %r against the 1-rank files" % (s, eq))
            if s == 3 and all(e for _, e in eq):
                fails.append("C2: sweep 3 already equals the 1-rank run (fewer than 3 crossings)")
        print("  C2: %s" % (wit[-1].strip() if wit else "no hand-over line"))
    nmsg = c3["text"].count(FACES)
    s3 = os.path.isfile(os.path.join(c3["dir"], "OUTPUT", "outloc-A%s.dat" % sr.sweep_tag(3)))
    s4 = os.path.isfile(os.path.join(c3["dir"], "OUTPUT", "outloc-A%s.dat" % sr.sweep_tag(4)))
    print("  C3: %r %d time(s), exit %s, sweep 3's exit file %s, sweep 4's %s; %s" %
          (FACES, nmsg, c3["rc"], s3, s4, last_line(c3)))
    if c3["rc"] == 0 or nmsg < 1 or s4 or not s3:
        fails.append("C3: exit %s, the refusal %d times, sweep 3 written %s, sweep 4 %s" % (c3["rc"], nmsg, s3, s4))
    if c3["rc"] == 0:
        eq = same_end(c1, c3, 1, 5)
        print("  C4: without the refusal, the 1024th piece against the 1-rank run: %r" % eq)
        fails.append("C4: without the refusal the run of the 1024th piece ended: %r against the 1-rank files" % eq)


def main():
    argv = sys.argv[1:4]
    argv[2] = os.path.abspath(argv[2])
    which = sys.argv[4]
    root = os.path.join(HERE, "OUTPUT", which)
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root)
    fails = []
    (groups if which == "groups" else faces)(argv, root, fails)
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] steady-rank-limits %s: 1023 at 2 ranks is the 1-rank run; 1024 stops the run%s" %
          (which, "" if which == "groups" else " (the count preset by the driver)"))


if __name__ == "__main__":
    main()

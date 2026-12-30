#!/usr/bin/env python3
"""ta-rank-record-cut: step-record-cut's identity in block mode (an owner map on 2 ranks: the root cuts the merged
records, every rank takes its verdict), a refusal that stops every rank alike, a record begun anew.

Deck D2: tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1 --blocks 2 (two blocks of 2 x 2 x 2 cells joined
by 101 at x = 0.075, the four 401 sites in block 1), NoDrag, NoHeat, 3 stages, dt = 1.37e-3, map 0,1 (block 2's
parcels on rank 1), one thread per rank.
  B   text and binary, 2 ranks: `run 3 dt 40` in one go against `out 3 dt 28 20 none 0 0 0` (the population at step
      20, carried on to step 28) continued by `run 3 dt 20 ... OUTPUT/popout.bin`: outloc-A and injection-A byte for
      byte; the root's notice per record, its row count the one-go binary file's rows of steps 21-28 by their time;
      each run reports its 2 ranks; the exit records of steps 21-28 lie in rank 1's block (the cut drops rows of the
      other rank's shards)
  S   text, 2 ranks: a directory at outloc-A.part.dat and a previous outloc-A.dat; a 2-step run (the begin refused at
      each step, the previous file kept) saved at step 2 records no exit record (-1); the directory removed, the
      continuation's outloc-A.dat = B's one-go file (no exit in steps 1-2): begun anew, one notice
  M   two materials, binary, 2 ranks (tools/block_run.box_deck --blocks 2, x = 0.15 a 301 wall, coupling/step-wall's
      input.ini and erosion/wall-flux's materials A and B; step-record-cut's ballistic parcels of M, in block 2, and
      one of A in block 1): `run 1 1e-5 40` against `out 1 1e-5 35 25 none 0 0 0` continued by `run 1 1e-5 15`: both
      exit records the one-go run's, one notice (outloc-A.bin, 1 row), outloc-B.bin's inode and modification time
      unchanged
  W   M's carried run with outloc-A.bin (to cut) read-only, 2 ranks: a non-zero exit, every stop line one text
      'IGLOO: OUTPUT/outloc-A.bin cannot be written (status ...', outloc-A.bin and outloc-B.bin with their bytes,
      modification times and inodes unchanged (skipped as root)
  R   M's carried run with outloc-B.bin cut 10 bytes short of its length at the save, 2 ranks: a non-zero exit, every
      stop line the same text naming outloc-B.bin (no rank stopped otherwise), outloc-A.bin (to cut) with its bytes,
      modification time and inode unchanged

Usage: check.py <mpiexec> <numproc-flag> <stepdrive>"""
import os
import shutil
import stat
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "..", "tools")
sys.path.insert(0, TOOLS)
import block_run  # noqa: E402
import inj_tools as it  # noqa: E402
import step_tools as st  # noqa: E402

RUN_TIMEOUT = 300
DT, N, K, J = 1.37e-3, 40, 20, 8
EXT = {"ascii": "dat", "binary": "bin"}
NOTE = " rows after the restart state dropped ("


def stop_texts(text):
    """The stop texts of a run's output: the lines whose text, after an optional 'ERROR STOP' (gfortran's prefix; ifx
    prints the text bare), starts with 'IGLOO: '."""
    found = set()
    for ln in text.splitlines():
        t = ln.strip()
        if t.startswith("ERROR STOP"):
            t = t[len("ERROR STOP"):].strip()
        if t.startswith("IGLOO: "):
            found.add(t)
    return found


#: the rule on both shapes: gfortran's and ifx's line of one stop, a notice and a warning that are no stop
SHAPES = stop_texts("ERROR STOP IGLOO: OUTPUT/a.bin x\nIGLOO: OUTPUT/a.bin x\n [IGLOO] OUTPUT/a.bin: notice\n"
                    " [WARNING] IGLOO: no\nIGLOO: OUTPUT/b.bin y  ")
if SHAPES != {"IGLOO: OUTPUT/a.bin x", "IGLOO: OUTPUT/b.bin y"}:
    sys.exit("[FAIL] ta-rank-record-cut: the stop-text rule reads %r from its two shapes" % (SHAPES,))


def main():
    mpiexec, flag, drv = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    root = os.path.join(HERE, "OUTPUT")
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root)
    fails = []
    deck = it.make_deck(os.path.join(root, "deck-d2"), ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1,
                                                        "--blocks", 2])

    def run(dd, args, tag):
        rc, text = block_run.launch(mpiexec, flag, 2, [drv, "--owner", "0,1"] + [str(a) for a in args], dd, tag,
                                    timeout=RUN_TIMEOUT)
        if rc != 0 or not block_run.witness(text, 2):
            fails.append("%s: exit %s, rank witness %s: %s" % (tag, rc, block_run.witness(text, 2),
                                                               block_run.stop_line(text)))
            return None
        return text

    ones, want = {}, {}
    for fmt in ("binary", "ascii"):
        one = it.write_case(os.path.join(root, "b-%s-one" % fmt[:3]), deck, "block record cut, one go", fmt=fmt)
        two = it.write_case(os.path.join(root, "b-%s-cut" % fmt[:3]), deck, "block record cut", fmt=fmt)
        t1 = run(one, ["run", 3, DT, N, "OUTPUT/full.bin"], "one")
        t2 = run(two, ["out", 3, DT, K + J, K, "none", 0, 0, 0, "OUTPUT/junk.bin"], "carry")
        t3 = run(two, ["run", 3, DT, N - K, "OUTPUT/cont.bin", "OUTPUT/popout.bin"], "cont") if t2 else None
        if not (t1 and t3):
            continue
        ones[fmt] = one
        for stem in ("outloc-A", "injection-A"):
            f = "%s.%s" % (stem, EXT[fmt])
            r = it.same_bytes(os.path.join(one, "OUTPUT", f), os.path.join(two, "OUTPUT", f), "B %s" % f, fails)
            if r is not None:
                print("  b %s: one go %d bytes, continued %d bytes, %s" % (f, r[0], r[1],
                                                                          "the same" if r[2] else "DIFFERENT"))
        notes = {ln.split(": ", 1)[0][len(" [IGLOO] OUTPUT/"):]: int(ln.split(": ", 1)[1].split()[0])
                 for ln in t3.splitlines() if NOTE in ln and ln.startswith(" [IGLOO] ")}
        if fmt == "binary":
            for stem, rel in (("outloc-A", False), ("injection-A", True)):
                rows = it.rows(os.path.join(one, "OUTPUT", stem + ".bin"))
                want[stem] = sum(1 for r in rows if K < int(round(r["time"] / DT)) + (1 if rel else 0) <= K + J)
        exp = {"%s.%s" % (stem, EXT[fmt]): want.get(stem) for stem in ("outloc-A", "injection-A")}
        print("  b %s: notices %r, the one-go rows of steps %d-%d %r" % (fmt, notes, K + 1, K + J, exp))
        if notes != exp or min(v or 0 for v in exp.values()) < 1:
            fails.append("B %s: the notices %r, expected %r" % (fmt, notes, exp))
        if fmt == "binary":
            rows = it.rows(os.path.join(one, "OUTPUT", "outloc-A.bin"))
            win = [r for r in rows if K < round(r["time"] / DT) <= K + J]
            far = sum(1 for r in win if r["X"] > 0.075)
            print("  b: %d exit rows in steps %d-%d, %d of them in block 2 (rank 1)" % (len(win), K + 1, K + J, far))
            if not win or far != len(win):
                fails.append("B: %d exit rows in steps %d-%d, %d in block 2" % (len(win), K + 1, K + J, far))
    # S: a record whose begin failed (a directory at the merged file's temporary name, a previous file), then a save
    if "ascii" in ones:
        dd = it.write_case(os.path.join(root, "s"), deck, "block record cut, s", fmt="ascii")
        p = os.path.join(dd, "OUTPUT", "outloc-A.dat")
        stale = b"a previous run's exit record\n"
        open(p, "wb").write(stale)
        os.makedirs(os.path.join(dd, "OUTPUT", "outloc-A.part.dat"))
        text = run(dd, ["run", 3, DT, 2, "OUTPUT/s.bin"], "s-first")
        os.rmdir(os.path.join(dd, "OUTPUT", "outloc-A.part.dat"))
        if text:
            warned = sum(1 for ln in text.splitlines() if "[WARNING] OUTPUT/outloc-A" in ln and "was not written" in ln)
            rec = st.pop_records(os.path.join(dd, "OUTPUT", "s.bin"), fails, "S s.bin")
            n = rec["mats"][0]["exit"][0] if rec else None
            print("  s: the begin refused at %d steps, the previous file %s, the exit length recorded %s" %
                  (warned, "kept" if open(p, "rb").read() == stale else "CHANGED", n))
            if warned != 2 or open(p, "rb").read() != stale or n != -1:
                fails.append("S: %d warnings (want 2), the exit length recorded %s (want -1)" % (warned, n))
            else:
                t4 = run(dd, ["run", 3, DT, N - 2, "OUTPUT/cont.bin", "OUTPUT/s.bin"], "s-cont")
                if t4:
                    r = it.same_bytes(os.path.join(ones["ascii"], "OUTPUT", "outloc-A.dat"), p, "S outloc-A.dat",
                                      fails)
                    note = [ln for ln in t4.splitlines() if ln.strip() == "[IGLOO] OUTPUT/outloc-A.dat: the population "
                            "file records no row of it at the save: begun anew, the file there replaced"]
                    print("  s: the continuation's exit record %s the one-go run's (no exit in steps 1-2), %d notices" %
                          ("is" if r and r[2] else "is NOT", len(note)))
                    if len(note) != 1:
                        fails.append("S: %d notices of the file replaced, expected 1" % len(note))
    # M and R: two materials
    tests = os.path.join(HERE, "..", "..")
    popm = [("A", 0.15 - 9.63e-3, 0.0213, 0.0171), ("A", 0.15 - 30.37e-3, 0.0388, 0.0121),
            ("B", 0.15 - 4.71e-3, 0.0417, 0.0335), ("B", 0.15 - 20.41e-3, 0.0329, 0.0283), ("A", 0.0604, 0.032, 0.007)]
    mdirs = {}
    for tag in ("one", "cut"):
        d = os.path.join(root, "m-" + tag)
        block_run.box_deck(d, ["--blocks", "2", "--no-inlet", "--outlet-code", "301", "--ug", "0"],
                           open(os.path.join(tests, "coupling", "step-wall", "input.ini")).read())
        for f in ("phase.txt", "properties.dat"):
            shutil.copy(os.path.join(tests, "erosion", "wall-flux", "INPUT", f), os.path.join(d, "INPUT", f))
        with open(os.path.join(d, "pop.txt"), "w") as f:
            f.write("material group x y z u v w T d N\n")
            for m, x, y, z in popm:
                f.write("%s 1 %r %r %r 100.0 0.0 0.0 600.0 3e-5 1e5\n" % (m, x, y, z))
        mdirs[tag] = d
    t1 = run(mdirs["one"], ["run", 1, 1e-5, 40, "OUTPUT/full.bin"], "m-one")
    t2 = run(mdirs["cut"], ["out", 1, 1e-5, 35, 25, "none", 0, 0, 0, "OUTPUT/junk.bin"], "m-carry")
    fb = os.path.join(mdirs["cut"], "OUTPUT", "outloc-B.bin")
    if t1 and t2 and os.path.isfile(fb):
        d2 = os.path.join(root, "r")
        shutil.copytree(mdirs["cut"], d2)
        rec = st.pop_records(os.path.join(d2, "OUTPUT", "popout.bin"), fails, "R popout.bin")
        lb = rec["mats"][1]["exit"][0] if rec else None
        if lb is None or lb <= 10:
            fails.append("R: outloc-B.bin's length at the save %r, expected more than 10 bytes" % lb)
        else:
            pa, pb = (os.path.join(d2, "OUTPUT", "outloc-%s.bin" % m) for m in ("A", "B"))
            open(pb, "r+b").truncate(lb - 10)
            sa = (open(pa, "rb").read(), os.stat(pa).st_mtime_ns, os.stat(pa).st_ino)
            rc, text = block_run.launch(mpiexec, flag, 2, [drv, "--owner", "0,1", "run", "1", "1e-5", "15",
                                                           "OUTPUT/cont.bin", "OUTPUT/popout.bin"], d2, "r",
                                        timeout=RUN_TIMEOUT)
            want_r = "IGLOO: OUTPUT/outloc-B.bin holds %d bytes, fewer than the %d the population file recorded at " \
                     "the save" % (lb - 10, lb)
            stopl = stop_texts(text)
            sa1 = (open(pa, "rb").read(), os.stat(pa).st_mtime_ns, os.stat(pa).st_ino)
            cut_a = os.path.getsize(pa) > rec["mats"][0]["exit"][0]
            print("  r: exit %s, %d distinct stop texts %r, outloc-A.bin (%s) unchanged %r" %
                  (rc, len(stopl), [x[:60] for x in stopl], "to cut" if cut_a else "NOT to cut",
                   [x == y for x, y in zip(sa, sa1)]))
            if rc in (0, None) or len(stopl) != 1 or not all(x.startswith(want_r) for x in stopl) or sa != sa1 or \
                    not cut_a or not block_run.witness(text, 2):
                fails.append("R: exit %s, stop texts %r (want one, %r), outloc-A.bin to cut %r, unchanged %r" %
                             (rc, stopl, want_r, cut_a, sa == sa1))
        # W: the record to cut cannot be written: every rank stops before any change
        if os.geteuid() == 0:
            print("  w: SKIP (root writes a read-only file)")
        else:
            d3 = os.path.join(root, "w")
            shutil.copytree(mdirs["cut"], d3)
            files = [os.path.join(d3, "OUTPUT", "outloc-%s.bin" % m) for m in ("A", "B")]
            os.chmod(files[0], stat.S_IRUSR)
            sw = [(open(f, "rb").read(), os.stat(f).st_mtime_ns, os.stat(f).st_ino) for f in files]
            rc, text = block_run.launch(mpiexec, flag, 2, [drv, "--owner", "0,1", "run", "1", "1e-5", "15",
                                                           "OUTPUT/cont.bin", "OUTPUT/popout.bin"], d3, "w",
                                        timeout=RUN_TIMEOUT)
            os.chmod(files[0], stat.S_IRUSR | stat.S_IWUSR)
            stopl = stop_texts(text)
            sw1 = [(open(f, "rb").read(), os.stat(f).st_mtime_ns, os.stat(f).st_ino) for f in files]
            want_w = "IGLOO: OUTPUT/outloc-A.bin cannot be written (status "
            print("  w: exit %s, %d distinct stop texts %r, outloc-A.bin and outloc-B.bin unchanged %r" %
                  (rc, len(stopl), [x[:60] for x in stopl], [x == y for x, y in zip(sw, sw1)]))
            if rc in (0, None) or len(stopl) != 1 or not all(x.startswith(want_w) for x in stopl) or sw != sw1 or \
                    not block_run.witness(text, 2):
                fails.append("W: exit %s, stop texts %r (want one, %r...), records unchanged %r" %
                             (rc, stopl, want_w, sw == sw1))
        b0 = os.stat(fb)
        t3 = run(mdirs["cut"], ["run", 1, 1e-5, 15, "OUTPUT/cont.bin", "OUTPUT/popout.bin"], "m-cont")
        if t3:
            for f in ("outloc-A.bin", "outloc-B.bin"):
                it.same_bytes(os.path.join(mdirs["one"], "OUTPUT", f), os.path.join(mdirs["cut"], "OUTPUT", f),
                              "M " + f, fails)
            b1 = os.stat(fb)
            notes = {ln.split(": ", 1)[0][len(" [IGLOO] OUTPUT/"):]: int(ln.split(": ", 1)[1].split()[0])
                     for ln in t3.splitlines() if NOTE in ln and ln.startswith(" [IGLOO] ")}
            kept = (b1.st_mtime_ns == b0.st_mtime_ns, b1.st_ino == b0.st_ino)
            print("  m: notices %r, outloc-B.bin modification time, inode unchanged %r" % (notes, kept))
            if notes != {"outloc-A.bin": 1} or not all(kept):
                fails.append("M: notices %r (want outloc-A.bin 1 row), outloc-B.bin kept %r" % (notes, kept))
    if fails:
        for f in fails:
            print("[FAIL] " + f)
        sys.exit(1)
    print("[PASS] ta-rank-record-cut: in block mode a continued run's records are cut by the root, written once; a "
          "refusal stops every rank alike before any change")


if __name__ == "__main__":
    main()

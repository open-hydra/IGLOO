#!/usr/bin/env python3
"""mpi-atomic-output -- the particle files of a decomposed run when a rank's shard or the merged file cannot be written.

    check.py <mpiexec> <numproc-flag> <path-to-IGLOO> <path-to-stepdrive>

mpi/consistency's deck (its input.ini, INPUT symlinked) on 2 ranks, one thread each, in OUTPUT/<leg>/:
  P1 ref    exit 0, `MPI ranks = 2`, the merged particle files, no shard (<name>.rank<r>.<ext>) and no temporary file
            (<stem>.part.<ext>) left, no warning
  P2 shard  a directory at rank 1's temporary shard of the trajectory file (trajectories-<mat>.rank1.part.dat) and a
            previous trajectories-<mat>.dat: exit 0, the root's warning `[WARNING] OUTPUT/trajectories-<mat>.dat was not
            written (status N)`, N > 0, once; the previous file as it was; no shard of it left (rank 0's, written,
            removed too); every other file P1's byte for byte
  P3 merge  a directory at the merged file's temporary name (outloc-<mat>.part.dat): exit 0, the warning once for
            outloc-<mat>.dat, no outloc-<mat>.dat, its two shards kept (the sweep's only copy of the records); every
            other file P1's
A full device: a symbolic link to /dev/full at a name the run writes; each write past the buffer fails with ENOSPC,
which a gfortran build does not report for the last write of its buffer (the size check at the close does). The
legs that rename the file run without the sync (atomic-output = nosync): the sync of a device fails on its own.
  P4 fmerge  atomic-output = nosync, the link at outloc-<mat>.part.dat and a previous outloc-<mat>.dat: exit 0, the
            warning once for outloc-<mat>.dat, the previous file as it was, its two shards kept, the link removed;
            every other file P1's
  P5 fshard  the link at rank 1's temporary shard of the trajectory file (trajectories-<mat>.rank1.part.dat) and a
            previous trajectories-<mat>.dat: exit 0, the warning once, the previous file as it was, no shard of it and
            no link left; every other file P1's
A time-accurate run in block mode (stepdrive under the owner map 0,1, 2 ranks, one thread each), in OUTPUT/<leg>/:
a 2-block box (tools/make_box_case.py, x = 0.15 a 301 wall), coupling/step-wall's input.ini (binary particle files,
erosion), its nine parcels in both blocks; `stepdrive --owner 0,1 out 1 1e-5 1 1 number 0 0 0 OUTPUT/popout-e.bin`:
one step, then an output (source-1, wall-1, the merged snapshots snapshot-<mat>-1.bin, popout-1.bin), the exit record
outloc-<mat>.bin merged at the step:
  K1 ref     exit 0, the rank witness, those files, no shard and no temporary file left, no warning; each material's
             snapshot holds every parcel of it, from both ranks
  K2 shard   a directory at rank 1's temporary snapshot shard (snapshot-A-1.rank1.part.bin) and a previous
             snapshot-A-1.bin: exit 0, the root's warning for snapshot-A-1.bin once, the previous file as it was, no
             shard of it left; every other file K1's byte for byte
  K3 merge   a directory at the merged snapshot's temporary name (snapshot-A-1.part.bin) and a previous
             snapshot-A-1.bin: the warning once, the previous file, both shards kept, each with a parcel row; the
             others K1's
  K4 false   [IGLOO-IO] atomic-output = false, K3's directory and one at the exit record's temporary name
             (outloc-A.part.bin): no warning, every file K1's (written in place)
  K5 record  a directory at rank 1's shard of the exit record (outloc-A.rank1.bin, opened under its own name): exit 0,
             the warning for outloc-A.bin once, no outloc-A.bin and no shard of it; the others K1's
  K6 status  `stepdrive --owner 0,1 popstat <path>`: the population file written by the root, each rank's status in
             its own log (OUTPUT/step-log.rank<r>.txt): OUTPUT/p.bin, POPSTAT 0 on both ranks and the file;
             OUTPUT/none/p.bin (no such directory), the same status > 0 on both ranks, no warning, no file
  K7 replace a directory at the exit record's temporary name (outloc-A.part.bin) and a previous outloc-A.bin: the
             step that begins the record replaces it whole or not at all: the warning once, the previous file, both
             shards of the step kept; the others K1's
  K8 append  two parcels of A aimed at the wall, one leaving in the first step, one in the second: the run above
             (outloc-A.bin, one row), then a directory at outloc-A.part.bin and a run continued from its population
             file (`out 1 1e-5 1 1 number 0 1 1 OUTPUT/popout-f.bin OUTPUT/popout-e.bin`): the record is appended to
             in place: no warning, the first run's bytes then one more row, no shard left
  K9 begin   K8's parcels for 2 steps (`out 1 1e-5 2 2 number 0 0 0 OUTPUT/popout-e.bin`), against the same run
             without an obstacle: K7's directory and previous file, the directory removed after step 1 (stepdrive
             --after-step): the warning for outloc-A.bin once, the record begun again at step 2 (the clean run's
             header and its rows after K8's first run, one row), never appended to the previous file; no shard left
  K10 fmerge atomic-output = nosync, the link to /dev/full at the merged snapshot's temporary name
             (snapshot-A-1.part.bin) and a previous snapshot-A-1.bin: the warning once, the previous file, both shards
             kept, the link removed; the others K1's
  K11 fappend K9's clean run with the exit record replaced by the link after step 1 (stepdrive --after-step `ln -sf
             /dev/full OUTPUT/outloc-A.bin`): the step-2 rows appended in place to a full device: the warning once for
             outloc-A.bin, the link still there, the two shards of step 2 kept; the others the clean run's
Where a leg changes the exit record (K5, K7, K9, K11), its population files are compared without their record
section, which holds that record's length and check at the save.
"""
import os
import re
import shutil
import struct
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
WARN = re.compile(r"^ \[WARNING\] OUTPUT/(\S+) was not written \(status (-?\d+)\)$", re.M)
PART = re.compile(r"(\.part\.[^./]+|\.part)$")
SHARD = re.compile(r"\.rank\d+\.")

mpiexec, npflag, exe, drv = sys.argv[1:5]
drv = os.path.abspath(drv)
src = os.path.join(HERE, "..", "consistency")
TESTS = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(TESTS, "tools"))
sys.path.insert(0, os.path.join(TESTS, "..", "scripts"))
import block_run  # noqa: E402
import igloo_particles as ipf  # noqa: E402
fails = []


def check(cond, msg):
    if not cond:
        fails.append(msg)


def with_mode(ini, mode):
    """ini with `atomic-output = mode` in its [IGLOO-IO] section (none: as it is)."""
    if not mode:
        return ini
    if ini.count("[IGLOO-IO]\n") != 1:
        raise SystemExit("[FAIL] an input.ini without exactly one [IGLOO-IO] line")
    return ini.replace("[IGLOO-IO]\n", "[IGLOO-IO]\natomic-output = %s\n" % mode)


def leg(name, plant=None, mode=None):
    d = os.path.join(HERE, "OUTPUT", name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, "OUTPUT"))
    os.symlink(os.path.realpath(os.path.join(src, "INPUT")), os.path.join(d, "INPUT"))
    open(os.path.join(d, "input.ini"), "w").write(with_mode(open(os.path.join(src, "input.ini")).read(), mode))
    if plant:
        plant(os.path.join(d, "OUTPUT"))
    env = dict(os.environ, OMP_NUM_THREADS="1", KMP_STACKSIZE="100M")
    with open(os.path.join(d, "run_out.txt"), "w") as fo, open(os.path.join(d, "run_err.txt"), "w") as fe:
        rc = subprocess.run([mpiexec, npflag, "2", exe], cwd=d, stdout=fo, stderr=fe, env=env).returncode
    log = open(os.path.join(d, "run_out.txt")).read()
    check(rc == 0, "%s: exit %d" % (name, rc))
    check("MPI ranks = 2" in log, "%s: no `MPI ranks = 2` (an MPI build?)" % name)
    o = os.path.join(d, "OUTPUT")
    files = {f: open(os.path.join(o, f), "rb").read() for f in os.listdir(o) if os.path.isfile(os.path.join(o, f))}
    return o, files, WARN.findall(log)


o1, ref, warned = leg("ref")
check(not warned, "P1: warnings %s" % warned)
check(not [f for f in ref if SHARD.search(f) or PART.search(f)], "P1: shards or temporary files left: %s" % sorted(ref))
traj = sorted(f for f in ref if f.startswith("trajectories-") and f.endswith(".dat"))
outl = sorted(f for f in ref if f.startswith("outloc-") and f.endswith(".dat"))
check(len(traj) == 1 and len(outl) == 1, "P1: trajectory and exit files %s %s" % (traj, outl))
if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
traj, outl = traj[0], outl[0]
previous = b"the previous trajectory file\n"


def plant_shard(o):
    os.mkdir(os.path.join(o, traj[:-4] + ".rank1.part.dat"))
    open(os.path.join(o, traj), "wb").write(previous)


o, files, warned = leg("shard", plant_shard)
check([w[0] for w in warned] == [traj] and all(int(w[1]) > 0 for w in warned), "P2: warnings %s, expected one for %s"
      % (warned, traj))
check(files.get(traj) == previous, "P2: %s is not the previous file" % traj)
check(not [f for f in files if SHARD.search(f)], "P2: shards left: %s" % sorted(f for f in files if SHARD.search(f)))
for f, b in ref.items():
    if f != traj:
        check(files.get(f) == b, "P2: %s is not P1's" % f)


def plant_merge(o):
    os.mkdir(os.path.join(o, outl[:-4] + ".part.dat"))


o, files, warned = leg("merge", plant_merge)
check([w[0] for w in warned] == [outl] and all(int(w[1]) > 0 for w in warned), "P3: warnings %s, expected one for %s"
      % (warned, outl))
check(outl not in files, "P3: an %s" % outl)
shards = sorted(f for f in files if SHARD.search(f))
check(shards == [outl[:-4] + ".rank0.dat", outl[:-4] + ".rank1.dat"], "P3: shards %s, expected the two of %s"
      % (shards, outl))
for f, b in ref.items():
    if f != outl:
        check(files.get(f) == b, "P3: %s is not P1's" % f)

FULL = "/dev/full"
previous_exit = b"the previous exit file\n"


def plant_fmerge(o):
    os.symlink(FULL, os.path.join(o, outl[:-4] + ".part.dat"))
    open(os.path.join(o, outl), "wb").write(previous_exit)


o, files, warned = leg("fmerge", plant_fmerge, mode="nosync")
check([w[0] for w in warned] == [outl] and all(int(w[1]) > 0 for w in warned), "P4: warnings %s, expected one for %s"
      % (warned, outl))
check(files.get(outl) == previous_exit, "P4: %s is not the previous file" % outl)
shards = sorted(f for f in files if SHARD.search(f))
check(shards == [outl[:-4] + ".rank0.dat", outl[:-4] + ".rank1.dat"], "P4: shards %s, expected the two of %s"
      % (shards, outl))
check(not os.path.lexists(os.path.join(o, outl[:-4] + ".part.dat")), "P4: the link at the temporary name left")
for f, b in ref.items():
    if f != outl:
        check(files.get(f) == b, "P4: %s is not P1's" % f)


def plant_fshard(o):
    os.symlink(FULL, os.path.join(o, traj[:-4] + ".rank1.part.dat"))
    open(os.path.join(o, traj), "wb").write(previous)


o, files, warned = leg("fshard", plant_fshard)
check([w[0] for w in warned] == [traj] and all(int(w[1]) > 0 for w in warned), "P5: warnings %s, expected one for %s"
      % (warned, traj))
check(files.get(traj) == previous, "P5: %s is not the previous file" % traj)
check(not [f for f in os.listdir(o) if SHARD.search(f)], "P5: shards or the link left: %s"
      % sorted(f for f in os.listdir(o) if SHARD.search(f)))
for f, b in ref.items():
    if f != traj:
        check(files.get(f) == b, "P5: %s is not P1's" % f)

# block mode: the parcels of coupling/ta-rank-wall's first deck (material, group, x y z u v w T d N), both blocks
POP = [("A", 1, 0.1407, 0.013, 0.024, 100.0, 0.0, 0.0, 600.0, 3e-5, 1e5),
       ("A", 2, 0.1203, 0.027, 0.035, 80.0, 20.0, 0.0, 600.0, 4e-5, 2e4),
       ("B", 1, 0.1009, 0.043, 0.016, 90.0, 0.0, 15.0, 600.0, 3e-5, 5e4),
       ("A", 1, 0.0604, 0.032, 0.007, 100.0, 0.0, 0.0, 600.0, 5e-5, 1e4),
       ("A", 1, 0.0406, 0.018, 0.042, 100.0, 0.0, 0.0, 600.0, 5e-5, 1e4),
       ("B", 1, 0.0203, 0.006, 0.028, 100.0, 0.0, 0.0, 600.0, 4e-5, 3e4),
       ("A", 2, 0.0107, 0.047, 0.047, 100.0, 0.0, 0.0, 600.0, 5e-5, 1e4),
       ("A", 1, 0.0712, 0.022, 0.022, 30.0, 0.0, 0.0, 600.0, 2e-5, 1e5),
       ("B", 1, 0.1306, 0.035, 0.045, -20.0, 0.0, 0.0, 600.0, 2e-5, 1e5)]
OUT = ["out", "1", "1e-5", "1", "1", "number", "0", "0", "0", "OUTPUT/popout-e.bin"]
LOG = re.compile(r"^step-log(\.rank\d+)?\.txt$")


def bleg(name, args=OUT, plant=None, mode=None, pop=None):
    d = os.path.join(HERE, "OUTPUT", name)
    ini = with_mode(open(os.path.join(TESTS, "coupling", "step-wall", "input.ini")).read(), mode)
    block_run.box_deck(d, ["--blocks", "2", "--no-inlet", "--outlet-code", "301", "--ug", "0"], ini)
    for f in ("phase.txt", "properties.dat"):
        shutil.copy(os.path.join(TESTS, "erosion", "wall-flux", "INPUT", f), os.path.join(d, "INPUT", f))
    with open(os.path.join(d, "pop.txt"), "w") as f:
        f.write("material group x y z u v w T d N\n")
        for r in pop or POP:
            f.write("%s %d " % r[:2] + " ".join(repr(v) for v in r[2:]) + "\n")
    o = os.path.join(d, "OUTPUT")
    if plant:
        plant(o)
    rc, log = block_run.launch(mpiexec, npflag, 2, [drv, "--owner", "0,1"] + list(args), d, "run")
    check(rc == 0, "%s: exit %s: %s" % (name, rc, block_run.stop_line(log)))
    check(block_run.witness(log, 2), "%s: no `MPI ranks = 2`" % name)
    files = {f: open(os.path.join(o, f), "rb").read() for f in os.listdir(o)
             if os.path.isfile(os.path.join(o, f)) and not LOG.match(f)}
    return o, files, WARN.findall(log)


def rows(path):
    try:
        return len(ipf.read(path)[1])
    except Exception:  # noqa: BLE001 -- a file that does not read as a particle file
        return None


previous = b"the previous snapshot\n"
# the block-mode legs stop when their reference fails (a failure of the steady legs above does not stop them)
nk = len(fails)
o1, bref, warned = bleg("k1-ref")
want = {"snapshot-A-1.bin", "snapshot-B-1.bin", "outloc-A.bin", "outloc-B.bin", "popout-1.bin", "popout-e.bin"}
check(want <= set(bref), "K1: files %s, expected %s among them" % (sorted(bref), sorted(want)))
check(not warned, "K1: warnings %s" % warned)
check(not [f for f in bref if SHARD.search(f) or PART.search(f)], "K1: shards or temporary files left: %s" % sorted(bref))
for m in ("A", "B"):
    n = rows(os.path.join(o1, "snapshot-%s-1.bin" % m)) if "snapshot-%s-1.bin" % m in bref else None
    check(n == sum(1 for r in POP if r[0] == m), "K1: snapshot-%s-1.bin holds %s rows, expected %d" %
          (m, n, sum(1 for r in POP if r[0] == m)))
if len(fails) > nk:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)


def no_records(f, b):
    """A population file without its record section (the lengths of records a leg made differ), else b."""
    if b is None or not f.startswith("popout") or b[:8] != b"IGLOOPOP" or struct.unpack_from("<i", b, 8)[0] != 4 or \
            not struct.unpack_from("<i", b, 24)[0] & 4:
        return b
    return b[:-(8 + 32 * struct.unpack_from("<i", b, 20)[0])]


def same_as_ref(tag, files, skip):
    cut = no_records if "outloc-A.bin" in skip else (lambda f, b: b)
    for f, b in bref.items():
        if f not in skip:
            check(cut(f, files.get(f)) == cut(f, b), "%s: %s is not K1's" % (tag, f))


def plant_bshard(o):
    os.mkdir(os.path.join(o, "snapshot-A-1.rank1.part.bin"))
    open(os.path.join(o, "snapshot-A-1.bin"), "wb").write(previous)


o, files, warned = bleg("k2-shard", plant=plant_bshard)
check([w[0] for w in warned] == ["snapshot-A-1.bin"] and all(int(w[1]) > 0 for w in warned),
      "K2: warnings %s, expected one for snapshot-A-1.bin" % warned)
check(files.get("snapshot-A-1.bin") == previous, "K2: snapshot-A-1.bin is not the previous file")
check(not [f for f in files if SHARD.search(f)], "K2: shards left: %s" % sorted(f for f in files if SHARD.search(f)))
same_as_ref("K2", files, {"snapshot-A-1.bin"})


def plant_bmerge(o):
    os.mkdir(os.path.join(o, "snapshot-A-1.part.bin"))
    open(os.path.join(o, "snapshot-A-1.bin"), "wb").write(previous)


o, files, warned = bleg("k3-merge", plant=plant_bmerge)
check([w[0] for w in warned] == ["snapshot-A-1.bin"] and all(int(w[1]) > 0 for w in warned),
      "K3: warnings %s, expected one for snapshot-A-1.bin" % warned)
check(files.get("snapshot-A-1.bin") == previous, "K3: snapshot-A-1.bin is not the previous file")
shards = sorted(f for f in files if SHARD.search(f))
check(shards == ["snapshot-A-1.rank0.bin", "snapshot-A-1.rank1.bin"], "K3: shards %s, expected the two of "
      "snapshot-A-1.bin" % shards)
for f in shards:
    n = rows(os.path.join(o, f))
    check(n is not None and n >= 1, "K3: %s holds %s parcel rows, expected one at least" % (f, n))
same_as_ref("K3", files, {"snapshot-A-1.bin"})

def plant_false(o):
    os.mkdir(os.path.join(o, "snapshot-A-1.part.bin"))
    os.mkdir(os.path.join(o, "outloc-A.part.bin"))


o, files, warned = bleg("k4-false", plant=plant_false, mode="false")
check(not warned, "K4: warnings %s" % warned)
check(not [f for f in files if SHARD.search(f) or PART.search(f)], "K4: shards or temporary files: %s" % sorted(files))
same_as_ref("K4", files, set())

o, files, warned = bleg("k5-record", plant=lambda o: os.mkdir(os.path.join(o, "outloc-A.rank1.bin")))
check([w[0] for w in warned] == ["outloc-A.bin"] and all(int(w[1]) > 0 for w in warned),
      "K5: warnings %s, expected one for outloc-A.bin" % warned)
check("outloc-A.bin" not in files, "K5: an outloc-A.bin")
check(not [f for f in files if SHARD.search(f)], "K5: shards left: %s" % sorted(f for f in files if SHARD.search(f)))
same_as_ref("K5", files, {"outloc-A.bin"})


def popstat(tag, path):
    o, files, warned = bleg(tag, args=["popstat", path])
    st = []
    for r in (0, 1):
        lg = os.path.join(o, "step-log.rank%d.txt" % r)
        v = [l.split()[1] for l in open(lg)] if os.path.isfile(lg) else []
        st.append(int(v[0]) if len(v) == 1 and v[0].lstrip("-").isdigit() else None)
    return o, files, warned, st


o, files, warned, st = popstat("k6-written", "OUTPUT/p.bin")
check(st == [0, 0], "K6: POPSTAT of the two ranks %s, expected 0 0" % st)
check(files.get("p.bin", b"")[:8] == b"IGLOOPOP", "K6: no population file OUTPUT/p.bin")
check(not warned, "K6: warnings %s" % warned)
o, files, warned, st = popstat("k6-failed", "OUTPUT/none/p.bin")
check(st[0] is not None and st[0] > 0 and st[1] == st[0], "K6: POPSTAT of the two ranks %s, expected the same "
      "status > 0" % st)
check(not warned, "K6: warnings %s (a status is given)" % warned)

previous_rec = b"the previous exit record\n"


def plant_rec(o):
    os.mkdir(os.path.join(o, "outloc-A.part.bin"))
    open(os.path.join(o, "outloc-A.bin"), "wb").write(previous_rec)


o, files, warned = bleg("k7-replace", plant=plant_rec)
check([w[0] for w in warned] == ["outloc-A.bin"] and all(int(w[1]) > 0 for w in warned),
      "K7: warnings %s, expected one for outloc-A.bin" % warned)
check(files.get("outloc-A.bin") == previous_rec, "K7: outloc-A.bin is not the previous file")
shards = sorted(f for f in files if SHARD.search(f))
check(shards == ["outloc-A.rank0.bin", "outloc-A.rank1.bin"], "K7: shards %s, expected the two of outloc-A.bin" % shards)
same_as_ref("K7", files, {"outloc-A.bin"})

POP_X = [("A", 1, 0.15 - 5e-4, 0.013, 0.024, 100.0, 0.0, 0.0, 600.0, 3e-5, 1e5),
         ("A", 1, 0.15 - 1.5e-3, 0.027, 0.035, 100.0, 0.0, 0.0, 600.0, 3e-5, 1e5),
         ("A", 2, 0.0604, 0.032, 0.007, 100.0, 0.0, 0.0, 600.0, 5e-5, 1e4),
         ("B", 1, 0.1306, 0.035, 0.045, -20.0, 0.0, 0.0, 600.0, 2e-5, 1e5)]
o, files, warned = bleg("k8-append", pop=POP_X)
first = files.get("outloc-A.bin", b"")
n1 = rows(os.path.join(o, "outloc-A.bin")) if first else None
check(not warned and n1 == 1, "K8 first run: warnings %s, %s exit rows of A (expected none, 1)" % (warned, n1))
os.mkdir(os.path.join(o, "outloc-A.part.bin"))
d = os.path.dirname(o)
rc, log = block_run.launch(mpiexec, npflag, 2, [drv, "--owner", "0,1", "out", "1", "1e-5", "1", "1", "number", "0", "1",
                                                "1", "OUTPUT/popout-f.bin", "OUTPUT/popout-e.bin"], d, "run2")
check(rc == 0 and block_run.witness(log, 2), "K8 continued run: exit %s, witness %s: %s" % (rc, block_run.witness(log, 2),
      block_run.stop_line(log)))
check(not WARN.findall(log), "K8 continued run: warnings %s" % WARN.findall(log))
after = open(os.path.join(o, "outloc-A.bin"), "rb").read() if os.path.isfile(os.path.join(o, "outloc-A.bin")) else b""
n2 = rows(os.path.join(o, "outloc-A.bin")) if after else None
check(after.startswith(first) and len(after) > len(first) and n2 == 2, "K8: outloc-A.bin %d bytes after %d, %s rows "
      "(expected the first run's bytes, then one more row: 2)" % (len(after), len(first), n2))
left = sorted(f for f in os.listdir(o) if SHARD.search(f) and not LOG.match(f))
check(not left, "K8: shards left: %s" % left)

OUT2 = ["out", "1", "1e-5", "2", "2", "number", "0", "0", "0", "OUTPUT/popout-e.bin"]
o9, files9, warned = bleg("k9-ref", args=OUT2, pop=POP_X)
ref2 = files9.get("outloc-A.bin", b"")
check(not warned and rows(os.path.join(o9, "outloc-A.bin")) == 2 and ref2.startswith(first[:64]),
      "K9 ref: warnings %s, %s exit rows of A (expected none, 2)" % (warned, rows(os.path.join(o9, "outloc-A.bin"))))
o, files, warned = bleg("k9-begin", args=OUT2 + ["--after-step", "1", "rmdir OUTPUT/outloc-A.part.bin"], pop=POP_X,
                        plant=plant_rec)
log9 = open(os.path.join(o, "step-log.txt")).read() if os.path.isfile(os.path.join(o, "step-log.txt")) else ""
check("AFTER 1 rmdir OUTPUT/outloc-A.part.bin" in log9, "K9: no AFTER line in the step log")
check([w[0] for w in warned] == ["outloc-A.bin"] and all(int(w[1]) > 0 for w in warned),
      "K9: warnings %s, expected one for outloc-A.bin" % warned)
got = files.get("outloc-A.bin")
want = ref2[:ipf.read_header(ref2)["header_size"]] + ref2[len(first):] if ref2 else None
check(got is not None and got == want, "K9: outloc-A.bin holds %s bytes, %s (expected %s: the clean run's header and "
      "its step-2 row)" % (None if got is None else len(got), "the previous file first" if got and
                           got.startswith(previous_rec) else "not the previous file first",
                           None if want is None else len(want)))
check(not [f for f in files if SHARD.search(f) or PART.search(f)],
      "K9: shards or temporary files: %s" % sorted(f for f in files if SHARD.search(f) or PART.search(f)))
for f in files9:
    if f != "outloc-A.bin" and not LOG.match(f):
        check(no_records(f, files.get(f)) == no_records(f, files9[f]), "K9: %s is not the clean run's" % f)


def plant_bfull(o):
    os.symlink(FULL, os.path.join(o, "snapshot-A-1.part.bin"))
    open(os.path.join(o, "snapshot-A-1.bin"), "wb").write(previous)


o, files, warned = bleg("k10-fmerge", plant=plant_bfull, mode="nosync")
check([w[0] for w in warned] == ["snapshot-A-1.bin"] and all(int(w[1]) > 0 for w in warned),
      "K10: warnings %s, expected one for snapshot-A-1.bin" % warned)
check(files.get("snapshot-A-1.bin") == previous, "K10: snapshot-A-1.bin is not the previous file")
shards = sorted(f for f in files if SHARD.search(f))
check(shards == ["snapshot-A-1.rank0.bin", "snapshot-A-1.rank1.bin"], "K10: shards %s, expected the two of "
      "snapshot-A-1.bin" % shards)
check(not os.path.lexists(os.path.join(o, "snapshot-A-1.part.bin")), "K10: the link at the temporary name left")
same_as_ref("K10", files, {"snapshot-A-1.bin"})

o, files, warned = bleg("k11-fappend", args=OUT2 + ["--after-step", "1", "ln -sf %s OUTPUT/outloc-A.bin" % FULL],
                        pop=POP_X)
log11 = open(os.path.join(o, "step-log.txt")).read() if os.path.isfile(os.path.join(o, "step-log.txt")) else ""
check("AFTER 1 ln -sf %s OUTPUT/outloc-A.bin" % FULL in log11, "K11: no AFTER line in the step log")
check([w[0] for w in warned] == ["outloc-A.bin"] and all(int(w[1]) > 0 for w in warned),
      "K11: warnings %s, expected one for outloc-A.bin" % warned)
check(os.path.islink(os.path.join(o, "outloc-A.bin")), "K11: outloc-A.bin is not the link planted")
shards = sorted(f for f in files if SHARD.search(f))
check(shards == ["outloc-A.rank0.bin", "outloc-A.rank1.bin"], "K11: shards %s, expected the two of outloc-A.bin"
      % shards)
for f in files9:
    if f != "outloc-A.bin" and not LOG.match(f):
        check(no_records(f, files.get(f)) == no_records(f, files9[f]), "K11: %s is not the clean run's" % f)

for f in fails:
    print("[FAIL] " + f)
if fails:
    sys.exit(1)
print("[PASS] mpi-atomic-output: P1-P5 (%s, %s), K1-K11" % (traj, outl))

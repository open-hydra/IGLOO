#!/usr/bin/env python3
"""mpi-atomic-output -- the particle files of a decomposed sweep when a rank's shard or the merged file cannot be written.

    check.py <mpiexec> <numproc-flag> <path-to-IGLOO>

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
"""
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
WARN = re.compile(r"^ \[WARNING\] OUTPUT/(\S+) was not written \(status (-?\d+)\)$", re.M)
PART = re.compile(r"(\.part\.[^./]+|\.part)$")
SHARD = re.compile(r"\.rank\d+\.")

mpiexec, npflag, exe = sys.argv[1:4]
src = os.path.join(HERE, "..", "consistency")
fails = []


def check(cond, msg):
    if not cond:
        fails.append(msg)


def leg(name, plant=None):
    d = os.path.join(HERE, "OUTPUT", name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, "OUTPUT"))
    os.symlink(os.path.realpath(os.path.join(src, "INPUT")), os.path.join(d, "INPUT"))
    shutil.copy(os.path.join(src, "input.ini"), os.path.join(d, "input.ini"))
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

for f in fails:
    print("[FAIL] " + f)
if fails:
    sys.exit(1)
print("[PASS] mpi-atomic-output: P1-P3 (%s, %s)" % (traj, outl))

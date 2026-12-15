#!/usr/bin/env python3
"""mpi-particle-binary -- the binary particle files at 1 and 4 ranks: the same bytes.

    check.py <mpiexec> <numproc-flag> <path-to-IGLOO>

mpi/consistency's deck (its input.ini, INPUT symlinked) with [IGLOO-IO] particle-format = binary, run at 1 rank and
at 4 ranks (the ctest thread count) in bin_n1/ and bin_n4/.
  M0  both runs exit 0; the 4-rank run printed `MPI ranks = 4`, the 1-rank run did not
  M1  no shard (*.rank<r>.bin) is left; the same .bin names in both
  M2  every .bin reads (magic, whole rows) and is the 1-rank run's byte for byte; at least 20 rows over the files
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import igloo_particles as ip  # noqa: E402

mpiexec, npflag, exe = sys.argv[1:4]
src = os.path.join(HERE, "..", "consistency")
fails, out = [], {}
for n in (1, 4):
    d = os.path.join(HERE, "bin_n%d" % n)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, "OUTPUT"))
    os.symlink(os.path.realpath(os.path.join(src, "INPUT")), os.path.join(d, "INPUT"))
    text = open(os.path.join(src, "input.ini")).read()
    open(os.path.join(d, "input.ini"), "w").write(text.replace("[IGLOO-IO]\n", "[IGLOO-IO]\nparticle-format = binary\n", 1))
    with open(os.path.join(d, "run_out.txt"), "w") as fo, open(os.path.join(d, "run_err.txt"), "w") as fe:
        rc = subprocess.run([mpiexec, npflag, str(n), exe], cwd=d, stdout=fo, stderr=fe).returncode
    log = open(os.path.join(d, "run_out.txt")).read()
    if rc != 0:
        fails.append("M0 %d rank(s): exit %d" % (n, rc))
    if ("MPI ranks = 4" in log) != (n == 4):
        fails.append("M0 %d rank(s): the rank witness is %s" % (n, "present" if n == 1 else "missing"))
    names = sorted(os.listdir(os.path.join(d, "OUTPUT")))
    if [f for f in names if ".rank" in f]:
        fails.append("M1 %d ranks: shards left: %s" % (n, [f for f in names if ".rank" in f]))
    out[n] = {f: os.path.join(d, "OUTPUT", f) for f in names if f.endswith(".bin")}
if not fails:
    if sorted(out[1]) != sorted(out[4]) or not out[1]:
        fails.append("M1 .bin files: %s at 1 rank, %s at 4" % (sorted(out[1]), sorted(out[4])))
    total = 0
    for f in sorted(out[1]):
        try:
            _, rows = ip.read(out[1][f])
            ip.read(out[4][f])
        except ValueError as e:
            fails.append("M2 %s: %s" % (f, e))
            continue
        total += len(rows)
        if f in out[4] and open(out[1][f], "rb").read() != open(out[4][f], "rb").read():
            fails.append("M2 %s: the 4-rank file is not the 1-rank file" % f)
    if total < 20:
        fails.append("M2 %d rows over the files: too few to compare" % total)
if fails:
    print("\n".join("[FAIL] " + f for f in fails))
    sys.exit(1)
print("[PASS] mpi-particle-binary: the binary particle files are the same bytes at 1 and 4 ranks")

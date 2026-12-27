#!/usr/bin/env python3
"""exchange-birth-ids: the ID columns of a steady sweep's text particle files when the largest ID it can write
passes 9 999 999, the narrow columns' limit.

zero-group-line's deck (A injected, B a 0-group line) with `plane-x = 0.03 0.08` and `time-end = 2e-3` s:
`test_exchange birth-ids <base>` sets B's birthBase to base (as many residues before the births) and adds two births
of B (cells (10, 3, 3) and (30, 2, 4) at 5 m/s), IDs base + 1 and base + 2; each crosses a plane and is inside at
time-end. One sweep, one thread, in OUTPUT/<leg>/:
  N  base 9 999 997, the largest ID 9 999 999: B's files at 8 characters (the plane's ID and parent 10 each)
  W  base 9 999 998, the largest ID 10 000 000: B's files at 20 (the plane's 2 x 20)
  H  base 99 999 998, the largest ID 100 000 000: at 20
  In each leg B's trajectory, scatter, exit, plane and snapshot files: every row splits on blanks into its header's
  columns, is as long as its layout at the leg's width, and holds its ID (the plane's ID and parent) right-justified in
  its column; each file holds rows of both IDs. A's files (its largest ID its few pinned parcels') at 8 characters in
  every leg.
  M  with <mpiexec> <flag>: W and H at 2 ranks (birth 1 drained on rank 0, birth 2 on rank 1; the driver reports
     `MPI ranks = 2`): every merged file of B the 1-rank file byte for byte.

Usage: check.py <test_exchange> [<mpiexec> <numproc flag>]"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "OUTPUT")
fails = []
drv = os.path.abspath(sys.argv[1])
mpi = sys.argv[2:4] if len(sys.argv) >= 4 else None
#: records.f90's layouts of this deck's rows (mech and thermo, no time column), w the ID column's width
LAY = {"trajectories": lambda w, p: [12] * 7 + [13, 13, w], "scatter": lambda w, p: [12] * 7 + [13, 13, w, 13],
       "outloc": lambda w, p: [12] * 6 + [13, 13, w, 5, 13],
       "planes": lambda w, p: [3] + [12] * 7 + [13, 13, 16, 16, 10, p, p, 16, 3],
       "snapshot": lambda w, p: [12] * 7 + [13, 13, w, 16]}
LEGS = (("n", 9999997, 8, 10), ("w", 9999998, 20, 20), ("h", 99999998, 20, 20))


def run(leg, base, n=None):
    """The driver's birth-ids sweep in OUTPUT/<leg>/ (n ranks under mpiexec when given): its exit code."""
    dd = os.path.join(OUT, leg)
    shutil.rmtree(dd, ignore_errors=True)
    os.makedirs(os.path.join(dd, "OUTPUT"))
    shutil.copy(os.path.join(HERE, "input.ini"), dd)
    os.symlink(os.path.realpath(os.path.join(HERE, "INPUT")), os.path.join(dd, "INPUT"))
    cmd = ([mpi[0], mpi[1], str(n)] if n else []) + [drv, "birth-ids", str(base)]
    env = dict(os.environ, OMP_NUM_THREADS="1")
    with open(os.path.join(dd, "run_out.txt"), "w") as o, open(os.path.join(dd, "run_err.txt"), "w") as e:
        rc = subprocess.run(cmd, cwd=dd, stdout=o, stderr=e, env=env).returncode
    text = open(os.path.join(dd, "run_out.txt")).read()
    gated = "[PASS] I1" in text
    if rc != 0 or not gated:
        fails.append("%s: the driver exited %d, I1 %s" % (leg, rc, "passed" if gated else "not passed"))
    if n and ("MPI ranks = %d" % n) not in text:
        fails.append("%s: no rank witness 'MPI ranks = %d' (a serial driver under mpiexec)" % (leg, n))
    return dd


def rows(path, widths, label):
    """(ID, parent or None) of every data row of a text particle file, each row checked against widths; None after a
    FAIL."""
    lines = open(path).read().split("\n")
    head = lines[0]
    cols = [c.strip().strip('"') for c in head.split("=", 1)[1].split(",")] if "variables" in head else []
    if "ID" not in cols or len(cols) != len(widths):
        fails.append("%s: %s has the columns %r, the layout %d" % (label, os.path.basename(path), cols, len(widths)))
        return None
    ks = [cols.index(c) for c in ("ID", "parent") if c in cols]
    out = []
    for line in lines[1:]:
        if not line or line.lstrip().lower().startswith("zone"):
            continue
        toks = line.split()
        ok = len(toks) == len(cols) and len(line) == sum(widths)
        for k in ks:
            a, b = sum(widths[:k]), sum(widths[:k + 1])
            ok = ok and toks[k].isdigit() and line[a:b] == "%*d" % (b - a, int(toks[k]))
        if not ok:
            fails.append("%s: %s: a row of %d fields (the header %d) and %d characters (the layout %d): %r" %
                         (label, os.path.basename(path), len(toks), len(cols), len(line), sum(widths), line))
            return None
        out.append(tuple(int(toks[k]) for k in ks))
    return out


one = {}
for leg, base, w, p in LEGS:
    dd = run(leg, base)
    one[leg] = dd
    for kind, lay in LAY.items():
        for mat, ww, pp in (("B", w, p), ("A", 8, 10)):
            f = os.path.join(dd, "OUTPUT", "%s-%s.dat" % (kind, mat))
            if not os.path.isfile(f):
                fails.append("%s: %s not written" % (leg, os.path.basename(f)))
                continue
            got = rows(f, lay(ww, pp), leg)
            if got is None:
                continue
            ids = set(r[0] for r in got)
            if mat == "B":
                want = {base + 1, base + 2}
                parents = set(r[1] for r in got if len(r) > 1)
                print("  %s: %s %d rows at %d characters, IDs %s%s" % (leg, os.path.basename(f), len(got),
                                                                       sum(lay(ww, pp)), sorted(ids),
                                                                       ", parents %s" % sorted(parents) if parents else ""))
                if ids != want or parents - {0}:
                    fails.append("%s: %s holds the IDs %r (expected %r), parents %r" %
                                 (leg, os.path.basename(f), sorted(ids), sorted(want), sorted(parents)))
            elif not got and kind in ("trajectories", "outloc"):
                fails.append("%s: %s holds no row" % (leg, os.path.basename(f)))

if mpi:
    for leg, base, w, p in LEGS[1:]:
        dd = run(leg + "-2r", base, n=2)
        for kind in LAY:
            name = "%s-B.dat" % kind
            a, b = os.path.join(one[leg], "OUTPUT", name), os.path.join(dd, "OUTPUT", name)
            same = os.path.isfile(a) and os.path.isfile(b) and open(a, "rb").read() == open(b, "rb").read()
            print("  M %s: %s at 2 ranks = 1 rank: %s" % (leg, name, same))
            if not same:
                fails.append("M %s: %s at 2 ranks differs from the 1-rank file" % (leg, name))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] exchange-birth-ids: a steady sweep's ID columns 20 wide above 9 999 999, 8 below, the same at 2 ranks")

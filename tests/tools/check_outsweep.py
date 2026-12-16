#!/usr/bin/env python3
"""out-sweep -- the non-writing sweep of obj_IGLOO%set_output (tests/support/outsweep.f90), run in the case dir.

Two runs of the driver at one thread: here sweep 0 written untagged, sweep 1 not written (tag -n), sweep 2 written
(tag -s2); in ref-all/ (`outsweep all`, the reference) every sweep written under the same tags.

  S0  the run printed the notice of each sweep: two `writes its files` lines (tags "" and "-s2"), one `writes no
      particle or grid file`, in that order; and writeout's notice after the non-writing sweep, once
  S1  OUTPUT/mem-0.bin, mem-1.bin, mem-2.bin: a whole number of 8-byte values, mem-0 not all zero
  S2  mem-1 (the non-writing sweep) is the reference's mem-1 (the same sweep written) byte for byte
  S3  mem-0 and mem-2 are the reference's byte for byte
  S4  no file of sweep 1: no name in OUTPUT/ with the tag -n
  S5  the particle files of the given kinds have rows, untagged and -s2 in OUTPUT/, -n in the reference; the given grid
      files exist, untagged and -s2 in OUTPUT/, -n in the reference; every .dat and .tec of the reference but its -n
      files is in OUTPUT/; every .dat and .tec of OUTPUT/ is the reference's file of the same name byte for byte
      (sweeps 0 and 2, particle and grid files)
  S6  every line the solver printed in each sweep is the reference's line, but the notices of set_output and writeout
      and the grid writer's lines: the counters, warnings and the scatter-cloud line of the non-writing sweep are those
      of the same sweep written

Usage: check_outsweep.py <material> [<kinds, comma-separated> [<grid files, comma-separated; default source>]]
"""
import difflib
import os
import sys

MAT = sys.argv[1] if len(sys.argv) > 1 else "A"
KINDS = tuple(sys.argv[2].split(",")) if len(sys.argv) > 2 else (
    "trajectories", "outloc", "planes", "snapshot", "scatter", "injection")
GRIDS = tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else ("source",)
REF = "ref-all"
fails = []


def words(path):
    with open(path, "rb") as fh:
        b = fh.read()
    return [b[i:i + 8] for i in range(0, len(b), 8)], len(b)


def solver_lines(path):
    """The lines of each sweep (key -1: the set-up), without the notices and the grid writer's lines."""
    out, cur = {-1: []}, -1
    for ln in open(path).read().splitlines():
        if ln.startswith(" ======== outsweep: SWEEP "):
            cur = int(ln.split()[3])
            out[cur] = []
            continue
        if not ln.strip() or "Writing tec-f" in ln or ln.startswith(
                (" [IGLOO] this sweep writes", " [IGLOO] writeout:")):
            continue
        out[cur].append(ln)
    return out


log = open("run_out.txt").read().splitlines()
notes = [ln.strip() for ln in log if ln.startswith(" [IGLOO] this sweep writes")]
want = ['[IGLOO] this sweep writes its files, tag ""', "[IGLOO] this sweep writes no particle or grid file",
        '[IGLOO] this sweep writes its files, tag "-s2"']
if notes != want:
    fails.append("S0 the sweeps' notices are %r, not %r" % (notes, want))
nwo = sum(1 for ln in log if ln.startswith(" [IGLOO] writeout: the last sweep wrote no file"))
if nwo != 1:
    fails.append("S0 writeout's notice of a sweep without files printed %d times, not once" % nwo)

for k, leg in ((0, "S3"), (1, "S2"), (2, "S3")):
    p, r = os.path.join("OUTPUT", "mem-%d.bin" % k), os.path.join(REF, "OUTPUT", "mem-%d.bin" % k)
    if not (os.path.isfile(p) and os.path.isfile(r)):
        fails.append("S1 %s or %s missing" % (p, r))
        continue
    w, n = words(p)
    wr, nr = words(r)
    if n % 8 or n == 0:
        fails.append("S1 %s holds %d bytes" % (p, n))
    if k == 0 and all(x in (b"\0" * 8, b"\0" * 7 + b"\x80") for x in w):
        fails.append("S1 mem-0.bin holds zeros only: the case deposits nothing")
    if n != nr:
        fails.append("%s mem-%d.bin holds %d bytes, the reference's %d" % (leg, k, n, nr))
        continue
    nd = sum(1 for a, b in zip(w, wr) if a != b)
    print("  mem-%d.bin vs %s (the same sweep written): %d of %d values differ" % (k, REF, nd, len(w)))
    if nd:
        fails.append("%s mem-%d.bin differs from the same sweep written in %d values" % (leg, k, nd))

names = sorted(os.listdir("OUTPUT"))
tagged_n = [f for f in names if "-n." in f]
if tagged_n:
    fails.append("S4 files of the non-writing sweep: %s" % tagged_n)

def has_rows(path):
    return os.path.isfile(path) and sum(1 for ln in open(path) if ln[:1] == " " and "variables" not in ln) > 0


# each written sweep under its own tag: a tag dropped from a file name leaves the -s2 (and -n) names absent
for kind in KINDS:
    for d, tag in (("OUTPUT", ""), ("OUTPUT", "-s2"), (os.path.join(REF, "OUTPUT"), "-n")):
        a = os.path.join(d, "%s-%s%s.dat" % (kind, MAT, tag))
        if not has_rows(a):
            fails.append("S5 %s missing or without rows" % a)
for grid in GRIDS:
    for d, tag in (("OUTPUT", ""), ("OUTPUT", "-s2"), (os.path.join(REF, "OUTPUT"), "-n")):
        a = os.path.join(d, "%s%s.tec" % (grid, tag))
        if not (os.path.isfile(a) and os.path.getsize(a) > 0):
            fails.append("S5 %s missing or empty" % a)
for f in sorted(os.listdir(os.path.join(REF, "OUTPUT"))):
    if os.path.splitext(f)[1] in (".dat", ".tec") and "-n." not in f and f not in names:
        fails.append("S5 %s of the reference is not in OUTPUT/" % f)
nfile = 0
for f in names:
    if os.path.splitext(f)[1] not in (".dat", ".tec"):
        continue
    r = os.path.join(REF, "OUTPUT", f)
    nfile += 1
    if not os.path.isfile(r):
        fails.append("S5 %s: the reference has no such file" % f)
    elif open(os.path.join("OUTPUT", f), "rb").read() != open(r, "rb").read():
        fails.append("S5 %s differs from the reference's" % f)
print("  %d particle and grid files compared with %s" % (nfile, REF))

mine, ref = solver_lines("run_out.txt"), solver_lines(os.path.join(REF, "run_out.txt"))
for k in sorted(set(mine) | set(ref)):
    a, b = mine.get(k, []), ref.get(k, [])
    if a != b:
        nd = sum(max(i2 - i1, j2 - j1) for op, i1, i2, j1, j2 in
                 difflib.SequenceMatcher(None, a, b, autojunk=False).get_opcodes() if op != "equal")
        fails.append("S6 sweep %d printed %d line(s) other than the same sweep written" % (k, nd))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] out-sweep: the non-writing sweep computed and printed what the same sweep written does, it wrote no "
      "file, and the written sweeps wrote the reference's bytes")

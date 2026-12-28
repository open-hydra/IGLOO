#!/usr/bin/env python3
"""The fixtures of step-id-width's continuation legs, written by the stepdrive of IGLOO 2.3.0 (8-character ID
columns): deck J (tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1, the four inlet cells 401), NoDrag, NoHeat,
`run 3 1e-4 200 OUTPUT/half.bin` at one thread, once with text particle files and once binary. Writes into <out>:
half-2.3.0.bin (the population, both runs' file the same bytes), outloc-A-2.3.0.dat, injection-A-2.3.0.dat,
outloc-A-2.3.0.bin, injection-A-2.3.0.bin, and prints their sizes and md5 sums.

Usage: make_fixture.py <stepdrive of IGLOO 2.3.0> <out>"""
import hashlib
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import inj_tools as it  # noqa: E402

drv, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
work = os.path.join(out, "work")
os.makedirs(work, exist_ok=True)
deck = it.make_deck(os.path.join(work, "deck-j"), ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1])
it.rewrite_inlets(deck, lambda m, n, p: (401, p))
fails, pops = [], []
for fmt, ext in (("ascii", "dat"), ("binary", "bin")):
    dd = it.write_case(os.path.join(work, fmt), deck, "IGLOO 2.3.0's files, " + fmt, fmt=fmt)
    rc = it.leg(drv, dd, ["run", 3, 1e-4, 200, "OUTPUT/half.bin"], "half", threads=1, fails=fails)[0]
    if rc != 0:
        continue
    for stem in ("outloc-A", "injection-A"):
        shutil.copy(os.path.join(dd, "OUTPUT", "%s.%s" % (stem, ext)), os.path.join(out, "%s-2.3.0.%s" % (stem, ext)))
    pops.append(open(os.path.join(dd, "OUTPUT", "half.bin"), "rb").read())
if len(pops) == 2 and pops[0] != pops[1]:
    fails.append("the text and the binary runs wrote different population files")
if pops:
    open(os.path.join(out, "half-2.3.0.bin"), "wb").write(pops[0])
for f in sorted(os.listdir(out)):
    p = os.path.join(out, f)
    if os.path.isfile(p):
        print("%-26s %6d bytes  md5 %s" % (f, os.path.getsize(p), hashlib.md5(open(p, "rb").read()).hexdigest()))
for f in fails:
    print("[FAIL] " + f)
sys.exit(1 if fails else 0)

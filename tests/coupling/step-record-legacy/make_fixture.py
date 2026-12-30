#!/usr/bin/env python3
"""The fixtures of step-record-legacy, written by the stepdrive of an IGLOO whose population file holds no record
section (IGLOO 2.5.0): deck D of step-record-cut (tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1),
NoDrag, NoHeat, text particle files (binary with the third argument `binary`), `out 3 1.37e-3 28 20 none 0 0 0
OUTPUT/junk.bin` at one thread (the population at step 20, the run carried on to step 28). Writes into <out>:
popout-2.5.0.bin, outloc-A-2.5.0.dat, injection-A-2.5.0.dat (binary: outloc-A-2.5.0.bin, injection-A-2.5.0.bin; its
population, the text run's byte for byte, only printed), and prints their sizes and md5 sums.

Usage: make_fixture.py <stepdrive of IGLOO 2.5.0> <out> [binary]"""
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
deck = it.make_deck(os.path.join(work, "deck-d"), ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1])
binary = len(sys.argv) > 3 and sys.argv[3] == "binary"
dd = it.write_case(os.path.join(work, "run"), deck, "IGLOO 2.5.0's files", fmt="binary" if binary else "ascii")
fails = []
rc = it.leg(drv, dd, ["out", 3, 1.37e-3, 28, 20, "none", 0, 0, 0, "OUTPUT/junk.bin"], "carry", threads=1,
            fails=fails)[0]
if rc != 0:
    print("\n".join(fails))
    sys.exit(1)
e = "bin" if binary else "dat"
for src, dst in (("popout.bin", None if binary else "popout-2.5.0.bin"), ("outloc-A." + e, "outloc-A-2.5.0." + e),
                 ("injection-A." + e, "injection-A-2.5.0." + e)):
    b = open(os.path.join(dd, "OUTPUT", src), "rb").read()
    if dst:
        shutil.copy(os.path.join(dd, "OUTPUT", src), os.path.join(out, dst))
    print("%s %d bytes md5 %s" % (dst or src, len(b), hashlib.md5(b).hexdigest()))
shutil.rmtree(work)

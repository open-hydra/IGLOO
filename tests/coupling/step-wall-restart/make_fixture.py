#!/usr/bin/env python3
"""The fixture of step-wall-restart's R12, written by the stepdrive of an IGLOO whose population file of a run with a
wall window and no injection sites is version 2 (IGLOO 2.5.0): this case's deck, input.ini and pop.txt, R2's run
`out 1 1e-4 12 5 number 0 0 0 OUTPUT/half12.bin` at one thread (the population at step 12, its open window 2 steps
long). Writes <out>/half12-2.5.0.bin and prints its size and md5 sum.

Usage: make_fixture.py <stepdrive of IGLOO 2.5.0> <out>"""
import hashlib
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
drv, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
work = os.path.join(out, "work")
shutil.rmtree(work, ignore_errors=True)
os.makedirs(os.path.join(work, "OUTPUT"))
for f in ("input.ini", "pop.txt"):
    shutil.copy(os.path.join(HERE, f), work)
os.symlink(os.path.realpath(os.path.join(HERE, "INPUT")), os.path.join(work, "INPUT"))
env = dict(os.environ, OMP_NUM_THREADS="1")
p = subprocess.run([drv, "out", "1", "1e-4", "12", "5", "number", "0", "0", "0", "OUTPUT/half12.bin"], cwd=work,
                   env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
if p.returncode != 0:
    sys.stdout.write(p.stdout.decode(errors="replace")[-2000:] + p.stderr.decode(errors="replace")[-2000:])
    sys.exit(1)
dst = os.path.join(out, "half12-2.5.0.bin")
shutil.copy(os.path.join(work, "OUTPUT", "half12.bin"), dst)
b = open(dst, "rb").read()
print("half12-2.5.0.bin %d bytes md5 %s" % (len(b), hashlib.md5(b).hexdigest()))
shutil.rmtree(work)

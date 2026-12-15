#!/usr/bin/env python3
"""step-pop-binary: a binary population file named by [IGLOO-Parameters] population starts a NEW run (its exit records
are replaced; only read_population continues a run), from the same parcels as the text it was written from.

Deck A, the three parcels of pop.txt. `stepdrive pop` writes OUTPUT/a.bin from them. Two runs of
`stepdrive run 1 1e-4 2 OUTPUT/o.bin`, each in its own directory with this input.ini but for the population key:
  OUTPUT/text  population = ../../pop.txt
  OUTPUT/new   population = ../a.bin, and OUTPUT/new/OUTPUT/outloc-A.dat seeded with a sentinel line first
  N1  the binary run prints " [IGLOO] time-accurate: population read from ../a.bin (binary): a new run from its
      parcels at its time, its exit records replaced (read_population continues a run)"
  N2  its outloc-A.dat was replaced: it starts with the header, the sentinel is gone
  N3  its o.bin equals the text run's byte for byte (the same parcels, the same two steps)

Usage: check.py <stepdrive>
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

NOTICE = (" [IGLOO] time-accurate: population read from ../a.bin (binary): a new run from its parcels at its time, "
          "its exit records replaced (read_population continues a run)")
SENTINEL = "SENTINEL of an earlier run\n"
fails = []
drv = os.path.abspath(sys.argv[1])
st.run(drv, ["pop", "OUTPUT/a.bin", "OUTPUT/b.bin"], "pop", fails=fails)
ini = open("input.ini").read()
here = os.getcwd()
outs = {}
for name, pop in (("text", "../../pop.txt"), ("new", "../a.bin")):
    d = os.path.join("OUTPUT", name)
    os.makedirs(os.path.join(d, "OUTPUT"), exist_ok=True)
    open(os.path.join(d, "input.ini"), "w").write(ini.replace("population  = pop.txt", "population  = " + pop))
    os.symlink(os.path.join("..", "..", "INPUT"), os.path.join(d, "INPUT"))
    if name == "new":
        open(os.path.join(d, "OUTPUT", "outloc-A.dat"), "w").write(SENTINEL)
    os.chdir(d)
    rc, out, err, _ = st.run(drv, ["run", 1, 1e-4, 2, "OUTPUT/o.bin"], "run", fails=fails)
    os.chdir(here)
    outs[name] = out
print("  binary run: %s" % next((ln for ln in outs.get("new", "").splitlines() if "population read" in ln), "(none)"))
if not fails:
    if NOTICE not in outs["new"].splitlines():
        fails.append("N1 the binary run did not print %r" % NOTICE)
    loc = open("OUTPUT/new/OUTPUT/outloc-A.dat").read()
    print("  binary run's outloc-A.dat starts %r" % loc[:24])
    if SENTINEL in loc or not loc.startswith(" variables="):
        fails.append("N2 the binary run's exit records were not replaced: %r" % loc[:80])
    if open("OUTPUT/text/OUTPUT/o.bin", "rb").read() != open("OUTPUT/new/OUTPUT/o.bin", "rb").read():
        fails.append("N3 the runs from the text and from the binary population differ")

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-pop-binary: a binary population named in input.ini starts a new run from its parcels")

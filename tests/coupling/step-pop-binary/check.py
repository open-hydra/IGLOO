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
  Z   a.bin with its first parcel's d, or its m, set to 0 (OUTPUT/zero-d.bin, zero-m.bin) named by the key: the read
      stops, "has an N, M, m or d that is not positive and finite"

Usage: check.py <stepdrive>
"""
import os
import struct
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

NOTICE = (" [IGLOO] time-accurate: population read from ../a.bin (binary): a new run from its parcels at its time, "
          "its exit records replaced (read_population continues a run)")
SENTINEL = "SENTINEL of an earlier run\n"
STOP_RC = int(os.environ.get("IGLOO_ERROR_STOP_RC", "128"))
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

# Z: a parcel of d = 0 or m = 0 in a binary file is refused at the read (d 8 bytes before the position, m 16)
if os.path.isfile("OUTPUT/a.bin"):
    slot = st.decode_pop("OUTPUT/a.bin")[2][0][1][0][1][0]
    raw = open("OUTPUT/a.bin", "rb").read()
    for name, at in (("zero-d", -8), ("zero-m", -16)):
        open("OUTPUT/%s.bin" % name, "wb").write(raw[:slot["offx"] + at] + struct.pack("<d", 0.0) +
                                                 raw[slot["offx"] + at + 8:])
        d = os.path.join("OUTPUT", name)
        os.makedirs(os.path.join(d, "OUTPUT"), exist_ok=True)
        open(os.path.join(d, "input.ini"), "w").write(ini.replace("population  = pop.txt",
                                                                  "population  = ../%s.bin" % name))
        os.symlink(os.path.join("..", "..", "INPUT"), os.path.join(d, "INPUT"))
        os.chdir(d)
        rc, out, err, _ = st.run(drv, ["run", 1, 1e-4, 1, "OUTPUT/o.bin"], "run", expect_rc=None)
        os.chdir(here)
        print("  Z %s: exit %d, %s" % (name, rc, (err.strip().splitlines() or ["(no stderr)"])[-1][:110]))
        if rc != STOP_RC or "has an N, M, m or d that is not positive and finite" not in err:
            fails.append("Z %s: exit %d (expected %d), the refusal %s in stderr"
                         % (name, rc, STOP_RC, "not" if "not positive and finite" not in err else "is"))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-pop-binary: a binary population named in input.ini starts a new run from its parcels; a parcel "
      "of d = 0 or m = 0 is refused")

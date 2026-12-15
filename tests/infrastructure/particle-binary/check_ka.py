#!/usr/bin/env python3
"""test_particle_bin's file through scripts/igloo_particles.py: the header (stream, material, groups, the columns,
their types and the outloc-with-time descriptors) and every value's 64 bits against ka-expected.txt.
Usage: check_ka.py <dir holding ka-outloc.bin and ka-expected.txt>"""
import os
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import igloo_particles as ip  # noqa: E402

d = sys.argv[1] if len(sys.argv) > 1 else "."
head, rows = ip.read(os.path.join(d, "ka-outloc.bin"))
want = [int(x, 16) for x in open(os.path.join(d, "ka-expected.txt")).read().split()]
cols = [("group", "<i8", "-"), ("X", "<f8", "F12.6"), ("Y", "<f8", "F12.6"), ("Z", "<f8", "F12.6"),
        ("T", "<f8", "F12.6"), ("|u_p|", "<f8", "F12.6"), ("alpha", "<f8", "F12.6"), ("mdot", "<f8", "E13.6E2"),
        ("Af", "<f8", "E13.6E2"), ("ID", "<i8", "I8"), ("time", "<f8", "ES16.8E2"), ("bc", "<i8", "I5"),
        ("d_p", "<f8", "E13.6E2")]
fails = []
if (head["kind"], head["material"], head["groups"], head["columns"]) != ("outloc", "K", 2, cols):
    fails.append("header: %s %s %d %s" % (head["kind"], head["material"], head["groups"], head["columns"]))
got = []
for r in rows:
    for n, t, _ in cols:
        got.append(struct.unpack("<Q", struct.pack("<q" if t == "<i8" else "<d", r[n].item()))[0])
if got != want:
    fails.append("%d of %d values differ from the words pushed" % (sum(a != b for a, b in zip(got, want)), len(want)))
if fails:
    print("\n".join("[FAIL] " + f for f in fails))
    sys.exit(1)
print("[PASS] the reader reads the writer's %d words exactly, with the header's columns" % len(want))

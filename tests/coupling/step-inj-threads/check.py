#!/usr/bin/env python3
"""step-inj-threads: the release record, the exit record and the population file at 1 and 4 threads, byte for byte.

A guard: the releases are made serially in site order (Shared_Step_Begin), so no thread count changes them; it turns
RED only under a change that makes the release order, the IDs or the drawn diameters depend on the threads. Deck J
(step-inj-train), N = 3, dt = 1e-4, 400 steps (156 releases, 100 exits: the comparison is not of empty files), with
the Dirac law and with the Rosin-Rammler law (x0 = 2 rp, n = 2.5: every parcel its own diameter, step-inj-train R).
Usage: check.py <stepdrive>"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import inj_tools as it  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
BOX = ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1]
for law, extra in (("dirac", []), ("rr", ["--law", 2.5, "RosinRammler"])):
    deck = it.make_deck(os.path.join(OUT, "deck-" + law), BOX + extra)
    runs = {}
    ok = True
    for n in (1, 4):
        dd = it.write_case(os.path.join(OUT, "%s-t%d" % (law, n)), deck, "%s, threads %d" % (law, n))
        rc = it.leg(drv, dd, ["run", 3, 1e-4, 400, "OUTPUT/end.bin"], "%s-t%d" % (law, n), threads=n, fails=fails)[0]
        runs[n] = dd
        ok = ok and rc == 0
    if not ok:
        continue
    rel1 = it.rows(os.path.join(runs[1], "OUTPUT", "injection-A.bin"))
    nexit = len(it.rows(os.path.join(runs[1], "OUTPUT", "outloc-A.bin")))
    ndiam = len(set(r["d_p"] for r in rel1))
    if len(rel1) != 156 or nexit != 100 or (law == "rr" and ndiam < 150):
        fails.append("%s: the one-thread run has %d releases, %d exits, %d distinct diameters (expected 156, 100, %s)" %
                     (law, len(rel1), nexit, ndiam, "1" if law == "dirac" else ">= 150"))
    for f in ("injection-A.bin", "outloc-A.bin", "end.bin"):
        pa, pb = os.path.join(runs[1], "OUTPUT", f), os.path.join(runs[4], "OUTPUT", f)
        if not (os.path.isfile(pa) and os.path.isfile(pb)):
            fails.append("%s: %s not written (1 thread: %s, 4 threads: %s)" %
                         (law, f, os.path.isfile(pa), os.path.isfile(pb)))
            continue
        a = open(pa, "rb").read()
        b = open(pb, "rb").read()
        print("  %s %s: %d bytes at 1 thread, %s at 4" % (law, f, len(a), "the same" if a == b else "DIFFERENT"))
        if a != b:
            fails.append("%s: %s differs between 1 and 4 threads" % (law, f))

it.finish(fails, "step-inj-threads", "releases, exits and the population the same at 1 and 4 threads")

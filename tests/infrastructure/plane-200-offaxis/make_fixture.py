#!/usr/bin/env python3
"""INPUT/bc.txt = tests/coupling/step-deck-a/INPUT/bc.txt (deck A: 60 x 5 x 5 cells, every face an outlet, 400) with
the z-max face (face 6) retagged 200. Run once from the case directory; the output is committed."""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(HERE, "..", "..", "coupling", "step-deck-a", "INPUT", "bc.txt")
n = 0
with open(src) as f, open(os.path.join(HERE, "INPUT", "bc.txt"), "w") as g:
    for line in f:
        t = line.split()
        if len(t) == 6 and t[1] == "6" and t[5] == "400":
            line = line[:-4] + "200\n"
            n += 1
        g.write(line)
print("INPUT/bc.txt written, %d face-6 records retagged 400 -> 200" % n)

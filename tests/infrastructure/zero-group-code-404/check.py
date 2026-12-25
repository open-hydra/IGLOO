#!/usr/bin/env python3
"""zero-group-code-404 -- a steady run whose every material line has 0 groups runs on a boundary file with a code
without an inlet payload: it pins no parcel, so it reads no inlet payload.

The boundary file of refusals/bc-code-404 (two-fam-bc-2blk's two blocks, one family, block 2's face 3 coded 404),
the phase file "A 0" and the face-injection keys of the refusal fixture:
  G1  the log names material 1, A, as a 0-group line whose parcels are born only
  G2  the run reaches its stop condition
  G3  injection-A.dat, outloc-A.dat, scatter-A.dat and trajectories-A.dat hold no data row
"""
import sys

LOG = "run_out.txt"
NOTICE = "[material 1] A: 0 groups -- its parcels are born only"
DATS = ("injection-A.dat", "outloc-A.dat", "scatter-A.dat", "trajectories-A.dat")


def data_rows(path):
    n = 0
    for ln in open(path):
        c = ln.split()
        try:
            [float(v) for v in c]
        except ValueError:
            continue
        n += 1 if c else 0
    return n


def main():
    log = open(LOG).read()
    bad = []
    if log.count(NOTICE) != 1:
        bad.append("G1: %d log lines name A as a 0-group line, expected 1" % log.count(NOTICE))
    if "Stop condition" not in log:
        bad.append("G2: no stop line in %s" % LOG)
    for f in DATS:
        try:
            n = data_rows("OUTPUT/" + f)
        except FileNotFoundError:
            bad.append("G3: OUTPUT/%s not written" % f)
            continue
        if n:
            bad.append("G3: %s holds %d data rows, expected none" % (f, n))
    for b in bad:
        print("[FAIL] " + b)
    if bad:
        return 1
    print("[PASS] zero-group-code-404: a run that pins no parcel runs on a 404 face, nothing injected")
    return 0


if __name__ == "__main__":
    sys.exit(main())

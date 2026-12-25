#!/usr/bin/env python3
"""db-code-404 -- a steady run with assigned positions runs on a boundary file with a code without an inlet payload.

Its own boundary file (../refusals/make_bc_refusals.py: two-fam-bc-2blk's two blocks, one family, block 2's face 2
at x = 0.15 coded 404), three parcels assigned at x = 0.01 m, y = 0.015, 0.025, 0.035 m, z = 0.025 m with u = 1 m/s.
The gas moves along x alone, so a parcel keeps its y and z and leaves through x = 0.15, where 404 acts as an outflow:
  D1  the run reaches its stop condition, all parcels out of the domain
  D2  three exit records, one per parcel, each at x = 0.15 with its assigned y and z (F12.6 floor) and code 404
"""
import sys

OUTL, LOG = "OUTPUT/outloc-A.dat", "run_out.txt"
REQ = {1: (0.015, 0.025), 2: (0.025, 0.025), 3: (0.035, 0.025)}
LX, TOL_POS = 0.15, 1.0e-6


def main():
    bad = []
    if not any("Stop condition : All particles out of domain!" in ln for ln in open(LOG)):
        bad.append("D1: no stop line 'All particles out of domain' in %s" % LOG)
    rows = {}
    for ln in open(OUTL):
        c = ln.split()
        if len(c) == 11 and c[8].isdigit():
            rows.setdefault(int(c[8]), []).append(c)
    if sorted(rows) != sorted(REQ) or any(len(r) != 1 for r in rows.values()):
        bad.append("D2: exit records of parcels %s, expected one each of %s" % (
            sorted((k, len(r)) for k, r in rows.items()), sorted(REQ)))
    for pid, (y0, z0) in sorted(REQ.items()):
        for c in rows.get(pid, []):
            x, y, z, code = float(c[0]), float(c[1]), float(c[2]), int(c[9])
            if abs(x - LX) > TOL_POS or abs(y - y0) > TOL_POS or abs(z - z0) > TOL_POS or code != 404:
                bad.append("D2: parcel %d left at (%g, %g, %g) code %d, expected (%g, %g, %g) code 404" % (
                    pid, x, y, z, code, LX, y0, z0))
    for b in bad:
        print("[FAIL] " + b)
    if bad:
        return 1
    print("[PASS] db-code-404: assigned positions run on a 404 face, 3 parcels out through it at x = 0.15")
    return 0


if __name__ == "__main__":
    sys.exit(main())

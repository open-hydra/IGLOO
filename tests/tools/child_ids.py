#!/usr/bin/env python3
"""IGLOO's child-ID rule (obj_condensed.f90 childID): the o-th child (1..RADIX) of the parcel with ID `parent` in a
group of n0 pinned parcels is B(g+1) + (parent - B(g) - 1)*RADIX + o, parent in generation g = (B(g), B(g+1)],
B(0) = 0, B(g+1) = B(g) + n0*RADIX**g."""
RADIX = 1000


def child_id(n0, parent, o):
    lo, s, hi = 0, n0, n0
    while parent > hi:
        lo, s = hi, s * RADIX
        hi = hi + s
    return hi + (parent - lo - 1) * RADIX + o


def child_phase(i):
    """A breakup child's scatter-marker phase (Lib_Statistics childPhase): the top 53 bits of splitmix64's finalizer
    of its ID, over 2**53."""
    m = (1 << 64) - 1
    z = i & m
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & m
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & m
    return ((z ^ (z >> 31)) >> 11) * 2.0 ** -53


def check_zones(zones, n0):
    """zones: the trajectory zones in file order (datcols.parcel_zones), images skipped. Returns (bad, n_late): the
    children whose ID is not child_id(n0, parent, ordinal) (ordinal: 1 + the earlier zones of the same parent), and
    the children of parents other than ID 1 (the rule and a dense census agree on parent 1's alone)."""
    seen, bad, n_late = {}, [], 0
    for z in zones:
        if z["image"] != 0 or z.get("segment", 0) != 0 or z["parent"] == 0:
            continue
        o = seen.get(z["parent"], 0) + 1
        seen[z["parent"]] = o
        n_late += z["parent"] != 1
        if z["id"] != child_id(n0, z["parent"], o):
            bad.append((z["id"], z["parent"], o, child_id(n0, z["parent"], o)))
    return bad, n_late

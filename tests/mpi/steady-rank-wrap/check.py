#!/usr/bin/env python3
"""mpi-steady-rank-wrap: steady block mode with periodic y faces inside each block (201) and a rank face along x.

    check.py <mpiexec> <numproc-flag> <blocksweep>

Deck: tools/make_box_case.py --blocks 2 --periodic-y (each block's faces 3 and 4 joined by 201 records; the twin
--blocks 4), standard/drag-stokes's input.ini with `[IGLOO-Physics] body-accel = 0.0 2000.0 0.0` (parcels drift up
and wrap through y = Ly, before and after the rank face), a plane at x = 0.1 m, `time-end = 0.014` s, `mollify = off`.
K = 1 (K = 3 on the twin): every parcel crosses each rank face once, the wraps stay inside a block. Legs and
comparisons: tools/steady_rank.py, text trajectories by rank_compare's exact rule after the join.
B  the same legs with `[IGLOO-IO] particle-format = binary`: from sweep K + 1 on every binary particle file is the
   1-rank file byte for byte (the image column included).
I  non-vacuity, on the 2-rank text trajectories of the last sweep: a zone `segment s image k`, s > 0 and k > 0, of
   the previous zone's parcel image (an image continued across the hand-over), and a zone `segment s image k`,
   s > 0, k > 0, that opens its parcel image (a wrap on the receiver).
D  rows by distance (`print-ds = 0.002` in place of `print-dcell`: a wrap writes its two rows, the image count and the
   last row's reference carried): the 2-block legs in text and with binary particle files, from sweep K + 1 on the
   1-rank sweep's; the hand-over rule not applied (it needs a row per cell crossing); I on the 2-rank text legs."""
import copy
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import datcols  # noqa: E402
import steady_rank as sr  # noqa: E402


def case():
    return sr.Case("steady-rank-wrap", "standard/drag-stokes", 2, "0,1", 1, sweeps=4, K=1, K4=3, gen=["--periodic-y"],
                   replace=(("gas-order    = 1\n", "gas-order    = 1\nmollify      = off\n"),
                            ("out-file    = S\n", "out-file    = S\nplane-x     = 0.1\n"),
                            ("heat-transfer = Ranz-Marshall\n",
                             "heat-transfer = Ranz-Marshall\nbody-accel    = 0.0 2000.0 0.0\n")),
                   add="[IGLOO-Parameters]\ntime-end = 0.014\n")


def images(c, legs, fails, label="I"):
    lg = legs["b2-n2"]
    zs = datcols.parcel_zones(os.path.join(lg["dir"], "OUTPUT", "trajectories-A%s.dat" % sr.sweep_tag(c.sweeps)))
    cont = opens = 0
    for zp, z in zip(zs, zs[1:]):
        if z["segment"] == 0 or z["image"] == 0:
            continue
        same = (zp["group"], zp["id"], zp["parent"], zp["image"]) == (z["group"], z["id"], z["parent"], z["image"])
        cont += same
        opens += not same
    print("  %s 2 ranks: %d zones continue an image across the hand-over, %d open an image on the receiver" %
          (label, cont, opens))
    if not cont or not opens:
        fails.append("%s: %d continued images, %d opened on the receiver (needs both > 0)" % (label, cont, opens))


def by_distance(c, argv, fails):
    d = copy.copy(c)
    d.name = c.name + "-ds"
    d.k_rule = False
    d.replace = c.replace + (("print-dcell = 1\n", "print-ds = 0.002\n"),)
    sr.pair_legs(d, argv, fails, "D")
    lg = os.path.join(sr.TESTS, "mpi", d.folder, "OUTPUT", d.name, "b2-n2")
    if os.path.isdir(os.path.join(lg, "OUTPUT")):
        images(d, {"b2-n2": dict(dir=lg)}, fails, "D I")
    else:
        fails.append("D I: no 2-rank text leg in %s" % lg)


if __name__ == "__main__":
    argv = sys.argv[1:]
    c = case()

    def extra(legs, fails):
        images(c, legs, fails)
        sr.binary_legs(c, argv, fails)
        by_distance(c, argv, fails)
    sr.run_case(c, argv, extra)

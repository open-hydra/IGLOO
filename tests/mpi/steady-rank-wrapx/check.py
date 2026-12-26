#!/usr/bin/env python3
"""mpi-steady-rank-wrapx[-ord2]: steady block mode with the periodic x faces (201) as a rank face.

    check.py <mpiexec> <numproc-flag> <blocksweep> [--ord2]

Deck: tools/make_box_case.py --blocks 2 --no-inlet --periodic-x (block 1's face 1 and the last block's face 2 joined
by 201 records; map 0,1: the joint at x = 0.075 m and the wrap at x = 0.15 m are both rank faces; the twin --blocks 4,
map 0,1,2,3), infrastructure/db-injection's input.ini (five database parcels of 11.89 um from x = 10 mm at 1 m/s in
the 10 m/s gas, Stokes drag, Ranz-Marshall heat) with `mollify = off` and `[IGLOO-Parameters] time-end = 0.0172` s:
each parcel travels 160 mm, through the joint (path 65 mm) and the wrap (140 mm) on 2 blocks, K = 2; through the
faces at path 27.5, 65, 102.5 mm and the wrap on 4 blocks, K = 4; 6 sweeps. Legs and comparisons: tools/steady_rank.py
(the template writes a row per cell, `print-dcell = 1`: a wrap's face row is the sender's, the re-entry cell's row the
receiver's). --ord2: gas order 2, `--gradient 1000 --wave-y 50` (600 K at x = 0, 750 K at the wrap, 50 cos(2 pi
y/Ly) K across y: the parcels, each at its own y, sample different gas) and the dimensionless columns in the rows
(`traj-variables = mech thermo adim`): the re-entry cell's row, the receiver's, reads the gas sample of the parcel's
last right-hand side, which the hand-over carries.
I  non-vacuity, on the 2-rank text trajectories of the last sweep: a zone `segment s image k`, s > 0, k > 0, that
   follows the same parcel's `segment s - 1 image k - 1`: the receiver opens the image the wrap begins."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import datcols  # noqa: E402
import steady_rank as sr  # noqa: E402


def case(order):
    rep = (("gas-order    = 1\n", "gas-order    = %d\nmollify      = off\n" % order),)
    gen = ["--no-inlet", "--periodic-x"]
    if order == 2:
        rep += (("out-file    = S\n", "out-file    = S\ntraj-variables = mech thermo adim\n"),)
        gen += ["--gradient", "1000", "--wave-y", "50"]
    return sr.Case("steady-rank-wrapx" + ("-ord2" if order == 2 else ""), "infrastructure/db-injection", 2, "0,1",
                   order, sweeps=6, K=2, K4=4, gen=gen, replace=rep, add="[IGLOO-Parameters]\ntime-end = 0.0172\n",
                   folder="steady-rank-wrapx")


def images(c, legs, fails):
    lg = legs["b2-n2"]
    zs = datcols.parcel_zones(os.path.join(lg["dir"], "OUTPUT", "trajectories-A%s.dat" % sr.sweep_tag(c.sweeps)))
    opens = 0
    for zp, z in zip(zs, zs[1:]):
        if z["segment"] == 0 or z["image"] == 0:
            continue
        opens += (zp["group"], zp["id"], zp["parent"], zp["image"] + 1, zp["segment"] + 1) == \
            (z["group"], z["id"], z["parent"], z["image"], z["segment"])
    print("  I 2 ranks: %d zones open on the receiver the image a wrap begins" % opens)
    if not opens:
        fails.append("I: no zone opens on the receiver the image the wrap's hand-over begins")


if __name__ == "__main__":
    c = case(2 if "--ord2" in sys.argv else 1)
    sr.run_case(c, [a for a in sys.argv[1:] if a != "--ord2"], lambda legs, fails: images(c, legs, fails))

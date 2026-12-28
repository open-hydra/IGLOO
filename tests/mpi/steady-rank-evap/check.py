#!/usr/bin/env python3
"""mpi-steady-rank-evap[-ord2]: steady block mode with a two-temperature liquid (P2T): the trajectory rows carry the
surface temperature, which reads the gas of the row's cell.

    check.py <mpiexec> <numproc-flag> <blocksweep> [--ord2]

Deck: tools/make_box_case.py --blocks 2 --kt 0.5 (parcels injected at half the gas temperature; the twin --blocks 4),
evaporation/temp-relax-p2t's input.ini and phase file (`liquid-conduction = P2T`, `k-liq`, `mu-liq`; a saturation
pressure of 0, no evaporation), a plane at x = 0.1 m, `time-end = 0.014` s, `mollify = off`; --ord2: gas order 2.
K = 1 (K = 3 on the twin). Legs and comparisons: tools/steady_rank.py.
S  non-vacuity: the 1-rank trajectories carry the surface-temperature column (Ts) and it varies along a path."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import datcols  # noqa: E402
import steady_rank as sr  # noqa: E402


def case(order):
    return sr.Case("steady-rank-evap" + ("-ord2" if order == 2 else ""), "evaporation/temp-relax-p2t", 2, "0,1", order,
                   sweeps=4, K=1, K4=3, gen=["--kt", "0.5"],
                   replace=(("gas-order    = 1\n", "gas-order    = %d\nmollify      = off\n" % order),
                            ("out-file    = S\n", "out-file    = S\nplane-x     = 0.1\n")),
                   add="[IGLOO-Parameters]\ntime-end = 0.014\n", folder="steady-rank-evap")


def surface(c, legs, fails):
    zs = datcols.parcel_zones(os.path.join(legs["b2-n1"]["dir"], "OUTPUT",
                                           "trajectories-A%s.dat" % sr.sweep_tag(c.sweeps)))
    names = zs[0]["names"] if zs else []
    col = [n for n in names if n.startswith("T") and n != "T"]
    spread = max((max(r[col[0]] for r in z["rows"]) - min(r[col[0]] for r in z["rows"]) for z in zs), default=0.0) \
        if col else 0.0
    print("  S: trajectory columns %s, surface column %s, largest change along a path %.3f K" % (names, col, spread))
    if not col or spread <= 0.0:
        fails.append("S: no surface-temperature column varying along a path (%s, %.3g)" % (col, spread))


if __name__ == "__main__":
    ord2 = "--ord2" in sys.argv
    argv = [a for a in sys.argv[1:] if a != "--ord2"]
    c = case(2 if ord2 else 1)
    sr.run_case(c, argv, lambda legs, fails: (surface(c, legs, fails),
                                              sr.pair_legs(c, argv, fails, "B") if ord2 else None))

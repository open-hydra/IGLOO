#!/usr/bin/env python3
"""step-inj-codes: the rate, the release velocity and temperature of the inlet codes 402, 403, 411 and 413.

Deck J (tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1) with its four face-1 cells rewritten, site order:
(1, 1) 402 (gp 0.5 kg/s/m^2, |v| 10 m/s along the inward normal, Tp 600 K), (1, 2) 403 (gp 0.5, kV 0.5, Tp 350 K),
(2, 1) 411 (the 401 record, field 2 the injection length delta = 1e-3 m), (2, 2) 413 (gp 0.5, delta 2e-3 m, Tp 350
K); the direction 'normal' (the gas direction, +x) but on 402; drag Stokes (the speed ratio over delta needs a drag
law), NoHeat, N = 3, dt = 1e-4, 3 stages, 400 steps, one thread.
  I1 per site the release rule at the site's release speed v (tools/inj_tools.release_train, tau_res = (0.0375 -
     1e-8)/v; the count never binds: the parcels accelerate toward the gas): 402 every 10 steps from step 11, 403
     every 19 from 20, 411 every 28 from 29, 413 every 21 from 22; 93 releases; clock, ID, M to 1e-12
  I2 the release velocity (v, 0, 0): 402 10 m/s, 403 kV |u_g| = 5 m/s (1e-11), 411 and 413 K |u_g|, K the Stokes
     speed ratio over delta (tools/inj_tools.k_stokes: 0.344180072, 0.459049394) to 1e-7 m/s (the solver's march is
     within ~1e-9 of u_g); T = 600, 350, 600, 350 K (1e-12)
  I3 at every step INJ mass + pending = (3 gp A + krho rho u A) (sum of dt) to 1e-12 relative
  I4 deck J with --rp 5e-5 and a Rosin-Rammler law (n = 2.5), cell (2, 1) a 411 with delta = 2e-2 m, the other cells
     400; Stokes, N = 3, dt = 1e-4, 400 steps: every row's d_p the first draw of its stream (1e-13), its velocity
     (u K(d_p), 0, 0) to 1e-7 m/s; at least 3 rows of 3 distinct diameters (the oracle: 9 of 9)
Usage: check.py <stepdrive>"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import inj_tools as it  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
deck = it.make_deck(os.path.join(OUT, "deck-c"), ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1])
CODE = {(1, 1): 402, (1, 2): 403, (2, 1): 411, (2, 2): 413}


def recode(m, n, p):
    w = p.split()
    c = CODE[(m, n)]
    if c == 402:
        return it.to402(1, 1, p)
    if c == 403:
        return 403, " ".join(["5.0E-01", "5.0E-01", "normal,", "normal,", "3.5E+02"] + w[5:9])
    if c == 411:
        return 411, " ".join([w[0], "1.0E-03"] + w[2:])
    return 413, " ".join(["5.0E-01", "2.0E-03", "normal,", "normal,", "3.5E+02"] + w[5:9])


it.rewrite_inlets(deck, recode)
ORDER = it.site_order(2, 2)
GPA = 0.5 * 0.025 * 0.025
RATES = [GPA, GPA, it.rate_401(2, 2), GPA]
V = [10.0, 5.0, 10.0 * it.k_stokes(1.0e-3), 10.0 * it.k_stokes(2.0e-3)]
TOL_U = [1e-11, 1e-11, 1e-7, 1e-7]
TP = [600.0, 350.0, 600.0, 350.0]
dd = it.write_case(os.path.join(OUT, "codes"), deck, "inlet codes 402, 403, 411, 413", drag="Stokes")
rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 400, "OUTPUT/end.bin"], "codes", threads=1, fails=fails)
if rc == 0:
    want, _ = it.release_train(4, ORDER, 3, [1e-4] * 400, RATES, v=V)
    for s, (first, gap) in enumerate(((11, 10), (20, 19), (29, 28), (22, 21))):
        st_ = [w["step"] for w in want if w["site"] == s]
        if st_[0] != first or set(b - a for a, b in zip(st_, st_[1:])) != {gap}:
            fails.append("I1: the oracle's train of code %d: steps %r" % (CODE[ORDER[s]], st_[:4]))
    got = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
    print("  codes: %d release rows, %d expected; release speeds %s m/s" % (len(got), len(want),
                                                                           ["%.9f" % v for v in V]))
    if len(got) != len(want) or len(want) != 93:
        fails.append("I1: %d release rows, expected %d (93)" % (len(got), len(want)))
    else:
        for r, w in zip(got, want):
            s = w["site"]
            if r["ID"] != w["ID"] or it.rel(r["time"], w["t"]) > 1e-12 or it.rel(r["M"], w["M"]) > 1e-12:
                fails.append("I1 code %d: release ID %d at %.16e, M %.16e; expected ID %d at %.16e, M %.16e" %
                             (CODE[ORDER[s]], r["ID"], r["time"], r["M"], w["ID"], w["t"], w["M"]))
                break
            if (abs(r["U"] - V[s]) > TOL_U[s] or abs(r["V"]) > 1e-11 or abs(r["W"]) > 1e-11
                    or it.rel(r["T"], TP[s]) > 1e-12):
                fails.append("I2 code %d: release ID %d velocity (%r, %r, %r), T %r; expected (%r, 0, 0), %r" %
                             (CODE[ORDER[s]], r["ID"], r["U"], r["V"], r["W"], r["T"], V[s], TP[s]))
                break
    d = it.parse(log)
    tsum = 0.0
    for s in range(1, 401):
        tsum += 1e-4
        inj = d["INJ"].get(s)
        if inj is None or it.rel(inj[0] + inj[5], sum(RATES) * tsum) > 1e-12:
            fails.append("I3 step %d: INJ %r, released + pending expected %.16e" % (s, inj, sum(RATES) * tsum))
            break

# I4: a 411 release's speed ratio reads the diameter drawn for it (the draw before initializePart)
deck4 = it.make_deck(os.path.join(OUT, "deck-i4"), ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1,
                                                    "--rp", 5.0e-5, "--law", 2.5, "RosinRammler"])
it.rewrite_inlets(deck4, lambda m, n, p: (411, " ".join([p.split()[0], "2.0E-02"] + p.split()[2:]))
                  if (m, n) == (2, 1) else None)
dd = it.write_case(os.path.join(OUT, "i4"), deck4, "411 with a Rosin-Rammler law", drag="Stokes")
rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 400, "OUTPUT/end.bin"], "i4", threads=1, fails=fails)
if rc == 0:
    got = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
    bad = [r["ID"] for r in got if abs(r["U"] - 10.0 * it.k_stokes(2.0e-2, d=r["d_p"])) > 1e-7
           or abs(r["V"]) > 1e-11 or abs(r["W"]) > 1e-11
           or it.rel(r["d_p"], 1.0e-4 * (-math.log(it.first_uniform(1, r["ID"]))) ** 0.4) > 1e-13]
    if len(got) < 3 or len(set(r["d_p"] for r in got)) < 3 or bad:
        fails.append("I4: %d rows, %d diameters, rows off u K(d_p) or the stream's d_p: IDs %r" %
                     (len(got), len(set(r["d_p"] for r in got)), bad[:5]))
it.finish(fails, "step-inj-codes", "the rate, velocity and temperature of codes 402, 403, 411 and 413 at release")

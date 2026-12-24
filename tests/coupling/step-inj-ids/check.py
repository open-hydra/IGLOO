#!/usr/bin/env python3
"""step-inj-ids: the ID of a released parcel by the cell rule, on two sites releasing at different steps with a size
law that draws.

Deck: tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1 --law 2.5 RosinRammler (step-inj-train's deck R:
x0 = 2 rp, n = 2.5), face-1 cell (1, 1) a 402 at 10 m/s and cell (1, 2) a 402 at 5 m/s along the inward normal (gp
0.5 kg/s/m^2, Tp 600 K, the record's radius and law), cells (2, 1), (2, 2) 400; NoDrag, NoHeat, N = 3, dt = 1e-4,
400 steps, one thread, particle-format binary. The sites in pinning order: site 1 = (1, 1), site 2 = (1, 2), S = 2.
  I1  the release record (injection-A.bin) = tools/inj_tools.release_train(4, sites, 3, dt, gp A, v = (10, 5)):
      count 60, per row the clock, the site's point (1e-12 m), M to 1e-12, and the ID base + s + S k (base 0: no
      population): site 1 every 10 steps from step 11 (IDs 1, 3, 5, ...), site 2 every 19 steps from step 20 (IDs 2,
      4, 6, ...)
  I2  each row's d_p = x0 (-ln u)^(1/2.5), u the first uniform of its ID's stream (seed 42, family 1:
      tools/inj_tools.first_uniform), to 1e-13; m_p = pi/6 2950 d_p^3 and N = M / m_p to 1e-12
  I3  the exit record (outloc-A.bin): release_train's exits (count 30, IDs, M to 1e-12)
  I4  end.bin (version 4): the group's ID base 0, lastID 77 (the largest ID released), the live slots' IDs the
      oracle's parcels in flight (30)
Usage: check.py <stepdrive>"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import inj_tools as it  # noqa: E402
import step_tools as st  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
deck = it.make_deck(os.path.join(OUT, "deck"), ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1,
                                                "--law", 2.5, "RosinRammler"])
SPEED = {(1, 1): "1.0E+01", (1, 2): "5.0E+00"}


def two402(m, n, p):
    if (m, n) not in SPEED:
        return None
    return 402, " ".join(["5.0E-01", SPEED[(m, n)], "0.0", "0.0", "6.0E+02"] + p.split()[5:9])


it.rewrite_inlets(deck, two402)
SITES = [(1, 1), (1, 2)]
GPA = 0.5 * 0.025 * 0.025
X0 = it.D_P  # one family: the record's radius rp, x0 = 2 rp (sampleDiameterS(2 rp, n))


def dp(ID):
    return X0 * (-math.log(it.first_uniform(1, ID))) ** (1.0 / 2.5)


dd = it.write_case(os.path.join(OUT, "ids"), deck, "the cell rule of a release's ID")
rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 400, "OUTPUT/end.bin"], "ids", threads=1, fails=fails)
if rc == 0:
    want, wext = it.release_train(4, SITES, 3, [1e-4] * 400, GPA, v=[10.0, 5.0])
    got = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
    print("  ids: %d release rows (%d expected), IDs %r ..." % (len(got), len(want), [r["ID"] for r in got[:6]]))
    if len(want) != 60 or len(got) != len(want):
        fails.append("I1: %d release rows, the oracle %d (expected 60)" % (len(got), len(want)))
    bad1, bad2 = [], []
    for r, w in zip(got, want):
        pt = it.point(SITES[w["site"]][0], SITES[w["site"]][1], 2, 2)
        if (r["ID"] != w["ID"] or it.rel(r["time"], w["t"]) > 1e-12 or it.rel(r["M"], w["M"]) > 1e-12
                or max(abs(r[c] - x) for c, x in zip("XYZ", pt)) > 1e-12):
            bad1.append((r["ID"], r["time"], r["M"], w["ID"], w["t"], w["M"]))
        mp = math.pi / 6.0 * it.RHO_P * r["d_p"] ** 3
        if it.rel(r["d_p"], dp(r["ID"])) > 1e-13 or it.rel(r["m_p"], mp) > 1e-12 or it.rel(r["N"], r["M"] / mp) > 1e-12:
            bad2.append((r["ID"], r["d_p"], dp(r["ID"])))
    if bad1:
        fails.append("I1: %d rows off the cell rule, first (ID, t, M) vs the oracle's: %r" % (len(bad1), bad1[:3]))
    if bad2:
        fails.append("I2: %d rows whose d_p is not their ID's stream's, first (ID, d_p, expected): %r" %
                     (len(bad2), bad2[:3]))
    ext = it.rows(os.path.join(dd, "OUTPUT", "outloc-A.bin"))
    if (len(wext) != 30 or sorted(r["ID"] for r in ext) != sorted(w["ID"] for w in wext)
            or any(it.rel(r["M"], w["M"]) > 1e-12 for r, w in zip(sorted(ext, key=lambda r: r["ID"]),
                                                                  sorted(wext, key=lambda w: w["ID"])))):
        fails.append("I3: exits %r, the oracle's %r" % (sorted(r["ID"] for r in ext)[:6],
                                                         sorted(w["ID"] for w in wext)[:6]))
    end = os.path.join(dd, "OUTPUT", "end.bin")
    if not os.path.isfile(end):
        fails.append("I4: no end.bin")
    else:
        ver, t, mats, win, inj = st.decode_pop(end, sites=True)
        last, slots = mats[0][1][0]
        live = sorted(s["ID"] for s in slots if s["time"] >= 0.0)
        fly = sorted(set(w["ID"] for w in want) - set(w["ID"] for w in wext))
        if ver != 4 or inj is None or inj[0]["bases"] != [0] or last != 77 or live != fly or len(fly) != 30:
            fails.append("I4: version %r, base %r, lastID %r, %d live IDs (expected 4, [0], 77, the oracle's 30)" %
                         (ver, None if inj is None else inj[0]["bases"], last, len(live)))

it.finish(fails, "step-inj-ids", "two sites at two cadences numbered by the cell rule, each diameter its ID's draw")

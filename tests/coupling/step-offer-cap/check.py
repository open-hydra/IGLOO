#!/usr/bin/env python3
"""step-offer-cap: the cap of r1 per stage count, 0.1, 0.4472, 0.4631 (one step keeps the parcel enthalpy within 1 %
of the slip kinetic energy), and its notice.

Deck A (../step-deck-a, gas at rest at 600 K), step-offer's 20 um parcel (N 2000, u = 1 m/s) alone, Stokes drag,
NoHeat (../step-books-ord2/input.ini, gas order 1), step-tolerance 1e-3, 1e-2, 0.1; `stepdrive offer p`, p = 1, 2, 3:
  C  offer = min(cap_p, ((p+1)! eps)^(1/(p+1))) / (a (1 + phi)) to 1e-12, a = 18 mu/(rho_p d^2), phi = M/(rho_g V)
  N  one notice in the run where the cap binds (1e-2: p = 1, 3; 0.1: every p), none elsewhere
Usage: check.py <stepdrive>"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import step_tools as st

CAP = {1: 0.1, 2: 0.4472135954999579, 3: 0.4631302700374247}
D, N = 2.0e-5, 2000.0
RHOG, VCELL = 1.2, 2.5e-3 * 1.0e-2 * 1.0e-2
fails = []
worst = [0.0]
drv = os.path.abspath(sys.argv[1])
ini0 = open(os.path.join(HERE, "..", "step-books-ord2", "input.ini")).read()
for k in ("gas-order      = 2", "heat-transfer = Stokes", "step-tolerance = 1e-3"):
    assert ini0.count(k) == 1
a = 18.0 * st.MU / (st.RHO * D * D)
phi = st.mass(D, N) / (RHOG * VCELL)
for eps in (1e-3, 1e-2, 0.1):
    dd = os.path.join(HERE, "OUTPUT", "eps-%g" % eps)
    os.makedirs(os.path.join(dd, "OUTPUT"), exist_ok=True)
    open(os.path.join(dd, "input.ini"), "w").write(ini0.replace("gas-order      = 2", "gas-order      = 1").replace(
        "heat-transfer = Stokes", "heat-transfer = NoHeat").replace("step-tolerance = 1e-3", "step-tolerance = %g" % eps))
    open(os.path.join(dd, "pop.txt"), "w").write("material x y z u v w T d N\nA 0.02375 0.025 0.025  1.0 0.0 0.0  "
                                                 "600.0 %r %r\n" % (D, N))
    os.symlink(os.path.join(HERE, "..", "step-deck-a", "INPUT"), os.path.join(dd, "INPUT"))
    here = os.getcwd()
    os.chdir(dd)
    for p in (1, 2, 3):
        rc, out, err, log = st.run(drv, ["offer", p], "offer-p%d" % p, fails=fails)
        if rc != 0:
            continue
        r = min(1.0, (math.factorial(p + 1) * eps) ** (1.0 / (p + 1)))
        capped = r > CAP[p]
        want = min(r, CAP[p]) / (a * (1.0 + phi))
        off = st.parse_log(log)["OFFERED"][0]
        n = out.count("-stage step takes r1 = ")
        print("  eps %g p=%d: offer %.12e (expected %.12e, r1 %.6f%s), %d notice(s)"
              % (eps, p, off, want, min(r, CAP[p]), " capped" if capped else "", n))
        worst[0] = max(worst[0], st.rel(off, want))
        if st.rel(off, want) > 1e-12:
            fails.append("C eps %g p=%d: offer %.16e, expected %.16e" % (eps, p, off, want))
        if n != (1 if capped else 0):
            fails.append("N eps %g p=%d: %d notices, expected %d" % (eps, p, n, 1 if capped else 0))
    os.chdir(here)
print("  offer against its closed form: largest relative difference %.2e" % worst[0])

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-offer-cap: r1 capped per stage count, one notice where the cap binds")

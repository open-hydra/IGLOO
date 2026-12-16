#!/usr/bin/env python3
"""step-offer-mach: the offer under the Mach-dependent drag laws, at slip Mach numbers where the slope along the slip
exceeds the Mach-0 Reynolds factor by 1.8 to 2.3.

One parcel at rest (N 1e-6: no load) in a gas moving along x (tools/make_box_case.py --rho RHO --ug U --no-inlet,
600 K, mu 1.8e-5, gamma 1.4: sound speed 491.0 m/s), drag law as the leg says, NoHeat, gas order 1 and 2
(../step-books-ord2/input.ini); `stepdrive factor` at the parcel's Reynolds and slip Mach numbers gives F, `stepdrive
offer p` then `stepdrive run p <offer> 1`, p = 1, 2, 3, in OUTPUT/<leg>/. ../../tools/mach_drag.py holds the laws as
docs/theory/physics/exchange/drag.md states them, their slope along the slip and the slip's exact decay (RK4).
  F  offer = r1 / (F a (1 + phi)) to 1e-7, a the secant drag rate at the parcel's slip (phi / 8 at gas order 2)
  B  F >= the largest slope along the parcel's slip, 0 .. U (its population: Re <= Re_p, Ma <= Ma_p); printed with
     the Mach-0 factor of the Reynolds table, 1.8 to 2.3 below the slope
  E  the slip after one step at the offer against the exact one: |error| / (slip eps) <= 1, eps = 1e-3
Legs: Carlson-Hoglund Ma 0.85 Re 25 (rho 12), Henderson Ma 0.99 Re 3e4 (rho 12), Crowe and Hermsen Ma 8 Re 0.1 (rho
0.012), each at gas orders 1 and 2.
Usage: check.py <stepdrive>"""
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import mach_drag as md
import step_bound as sb
import step_tools as st

EPS = 1.0e-3
VCELL = 2.5e-3 * 1.0e-2 * 1.0e-2
A0 = math.sqrt(1.4 * 287.0 * 600.0)
# leg, law, slip Mach number, Reynolds number, gas density
LEGS = (("ch", "Carlson-Hoglund", 0.85, 25.0, 12.0), ("hd", "Henderson", 0.99, 3.0e4, 12.0),
        ("cr", "Crowe", 8.0, 0.1, 0.012), ("hm", "Hermsen", 8.0, 0.1, 0.012))
fails = []
worst = {"F": 0.0, "E": 0.0}
drv = os.path.abspath(sys.argv[1])
ini0 = open(os.path.join(HERE, "..", "step-books-ord2", "input.ini")).read()
for k in ("gas-order      = 2", "drag          = Stokes", "heat-transfer = Stokes"):
    assert ini0.count(k) == 1
nodes = 10.0 ** (-6.0 + (np.arange(1, 2801) - 0.5) / 200.0)


def mach0_factor(law, Re):
    """the Reynolds table of the laws without a Mach number (running maximum of the Mach-0 slope, 200 per decade)"""
    s = md.slope_mach0(law, nodes)
    run = np.maximum.accumulate(np.maximum(np.where(np.isfinite(s), s, 1.0), 1.0))
    return run[min(max(math.ceil((math.log10(max(Re, 1e-6)) + 6.0) * 200 + 0.5), 1), 2800) - 1]


for tag0, law, Ma, Re, rho in LEGS:
    U = Ma * A0
    deck = os.path.join(HERE, "OUTPUT", "deck-rho%g-u%.6g" % (rho, U))
    if not os.path.isdir(deck):
        os.makedirs(deck)
        subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), deck, "--rho",
                        "%g" % rho, "--ug", "%.17g" % U, "--no-inlet"], check=True, stdout=subprocess.DEVNULL)
        for f in ("phase.txt", "properties.dat"):
            os.symlink(os.path.join("..", "..", "..", "..", "common", f), os.path.join(deck, f))
    blk = st.read_solfile(os.path.join(deck, "solfile.tec"))
    gas, U = sb.gas_of(blk), blk[0]["U"][0]
    d = Re * gas["mu"] / (gas["rho"] * U)
    Re = gas["rho"] * U * d / gas["mu"]
    Ma = U / math.sqrt(gas["gam"] * gas["R"] * gas["T"])
    a = md.drag_rate(law, d, U, gas)
    ws = U * np.linspace(1e-5, 1.0, 20001)
    smax = float(np.nanmax(md.slope(law, gas["rho"] * ws * d / gas["mu"], ws / math.sqrt(gas["gam"] * gas["R"] *
                                                                                          gas["T"]), gas["gam"])))
    M = 1.0e-6 * math.pi / 6 * 2950.0 * d ** 3
    for order in (1, 2):
        tag = "%s-o%d" % (tag0, order)
        phi = M / (gas["rho"] * VCELL) / (8.0 if order == 2 else 1.0)
        dd = os.path.join(HERE, "OUTPUT", tag)
        os.makedirs(os.path.join(dd, "OUTPUT"), exist_ok=True)
        ini = ini0.replace("gas-order      = 2", "gas-order      = %d" % order)
        ini = ini.replace("drag          = Stokes", "drag          = %s" % law)
        open(os.path.join(dd, "input.ini"), "w").write(ini.replace("heat-transfer = Stokes", "heat-transfer = NoHeat"))
        open(os.path.join(dd, "pop.txt"), "w").write("material x y z u v w T d N\nA 0.02 0.0255 0.0255  0.0 0.0 0.0  "
                                                     "600.0 %r 1.0e-6\n" % d)
        open(os.path.join(dd, "points.txt"), "w").write("%r %r 1.0\n" % (Re, Ma))
        os.symlink(deck, os.path.join(dd, "INPUT"))
        here = os.getcwd()
        os.chdir(dd)
        rc, out, err, log = st.run(drv, ["factor", "points.txt"], "factor", fails=fails)
        F = [float(ln.split()[4]) for ln in log if ln.startswith("FACTOR ")] if rc == 0 else []
        F = F[0] if F else float("nan")
        F0 = mach0_factor(law, Re)
        print("  %s: %s, d %.6g m, slip %.6g m/s, Re %.6g, Ma %.4f, gas order %d: F %.6f, largest slope on the slip "
              "%.6f (Mach-0 factor %.6f, %.2f below it)" % (tag, law, d, U, Re, Ma, order, F, smax, F0, smax / F0))
        if not F >= smax:
            fails.append("B %s: F %.6f below the largest slope along the slip %.6f" % (tag, F, smax))
        for p in (1, 2, 3):
            rc, out, err, log = st.run(drv, ["offer", p], "offer-p%d" % p, fails=fails)
            if rc != 0:
                continue
            off = st.parse_log(log)["OFFERED"][0]
            if math.isfinite(F):
                want = sb.r1(p, EPS) / (F * a * (1.0 + phi))
                worst["F"] = max(worst["F"], st.rel(off, want))
                if st.rel(off, want) > 1e-7:
                    fails.append("F %s p=%d: offer %.16e, expected %.16e (rel %.2e)" % (tag, p, off, want,
                                                                                         st.rel(off, want)))
            rc, out, err, log = st.run(drv, ["run", p, repr(off), 1, "OUTPUT/run-p%d.bin" % p], "run-p%d" % p,
                                       fails=fails)
            par = st.parse_log(log)["PARCEL"] if rc == 0 else []
            if len(par) != 1:
                fails.append("E %s p=%d: %d parcels after the step" % (tag, p, len(par)))
                continue
            e = abs((U - par[0]["v"][0]) - md.exact_slip(law, d, U, off, gas)) / (U * EPS)
            worst["E"] = max(worst["E"], e)
            print("    p=%d: offer %.12e, error / (slip eps) %.4f" % (p, off, e))
            if not e <= 1.0:
                fails.append("E %s p=%d: one step at the offer misses the slip by %.4f eps" % (tag, p, e))
        os.chdir(here)
print("  offer against its closed form: largest relative difference %.2e; largest error / (slip eps) %.4f"
      % (worst["F"], worst["E"]))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-offer-mach: under the Mach-dependent laws one step at the offer stays within the tolerance")

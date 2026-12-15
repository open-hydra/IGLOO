#!/usr/bin/env python3
"""step-offer-drag: the drag factor of the offer under laws other than Stokes.

One parcel at rest (N 1e-6: no load) in a gas moving along x (tools/make_box_case.py --rho 12 --ug U --no-inlet, at
600 K, mu 1.8e-5), drag law as the leg says, NoHeat (../step-books-ord2/input.ini, gas order 1); `stepdrive offer p`
then `stepdrive run p <offer> 1`, p = 1, 2, 3, in OUTPUT/<leg>/. tools/step_bound.py holds the laws, the factor's
table (the running maximum of 1 + dln(Cd Re)/dln Re, 200 nodes per decade) and the slip's exact decay (RK4).
  F  offer = r1 / (F a (1 + phi)) to 1e-7, a the secant drag rate at the parcel's slip, F the table's value at its
     Reynolds number (Stokes: F = 1, the offer of today to 1e-12)
  E  the slip after one step at the offer against the exact one: |error| / (slip eps) <= 1, eps = 1e-3
     (Schiller-Naumann at Re 10 and 1000, Newton at 1000, Carlson-Hoglund at 933: 0.31 to 0.76; Stokes 0.93 to 0.99)
  K  Morsi-Alexander at Re 1e5: F = 2.1514, the running maximum, not the local 1 + s = 2.0309
  N  Carlson-Hoglund: the notice that its factor is taken at Mach 0, once in the run
Usage: check.py <stepdrive>"""
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import step_tools as st
import step_bound as sb

EPS = 1.0e-3
VCELL = 2.5e-3 * 1.0e-2 * 1.0e-2
LEGS = (("stokes", "Stokes", 1.0e-6, 15.0), ("sn-10", "Schiller-Naumann", 1.0e-6, 15.0),
        ("sn-1000", "Schiller-Naumann", 1.0e-4, 15.0), ("newton", "Newton", 1.0e-4, 15.0),
        ("ma-1e5", "Morsi-Alexander", 1.0e-3, 150.0), ("ch-933", "Carlson-Hoglund", 1.0e-4, 14.0))
fails = []
worst = {"Stokes": 0.0, "factor": 0.0}
drv = os.path.abspath(sys.argv[1])
ini0 = open(os.path.join(HERE, "..", "step-books-ord2", "input.ini")).read()
for k in ("gas-order      = 2", "drag          = Stokes", "heat-transfer = Stokes"):
    assert ini0.count(k) == 1
decks = {}
for tag, law, d, U in LEGS:
    if U not in decks:
        deck = os.path.join(HERE, "OUTPUT", "deck-u%g" % U)
        os.makedirs(deck, exist_ok=True)
        subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), deck, "--rho", "12",
                        "--ug", "%g" % U, "--no-inlet"], check=True, stdout=subprocess.DEVNULL)
        for f in ("phase.txt", "properties.dat"):
            os.symlink(os.path.join("..", "..", "..", "..", "common", f), os.path.join(deck, f))
        decks[U] = deck
    gas = sb.gas_of(st.read_solfile(os.path.join(decks[U], "solfile.tec")))
    tab = sb.factor_table("Wen-Yu" if law == "Carlson-Hoglund" else law)
    Re = gas["rho"] * U * d / gas["mu"]
    F = sb.factor(tab, Re)
    a = sb.drag_rate(law, d, U, gas)
    phi = 1.0e-6 * math.pi / 6 * 2950.0 * d ** 3 / (gas["rho"] * VCELL)
    dd = os.path.join(HERE, "OUTPUT", tag)
    os.makedirs(os.path.join(dd, "OUTPUT"), exist_ok=True)
    open(os.path.join(dd, "input.ini"), "w").write(ini0.replace("gas-order      = 2", "gas-order      = 1").replace(
        "drag          = Stokes", "drag          = %s" % law).replace("heat-transfer = Stokes", "heat-transfer = NoHeat"))
    open(os.path.join(dd, "pop.txt"), "w").write("material x y z u v w T d N\nA 0.02 0.0255 0.0255  0.0 0.0 0.0  600.0 "
                                                 "%r 1.0e-6\n" % d)
    os.symlink(os.path.abspath(decks[U]), os.path.join(dd, "INPUT"))
    here = os.getcwd()
    os.chdir(dd)
    print("  %s: %s, d %g m, slip %g m/s, Re %.6g, F %.10f" % (tag, law, d, U, Re, F))
    if law == "Morsi-Alexander" and abs(F - 2.1514318) > 1e-6:
        fails.append("K: the table's factor %.10f, expected 2.1514318 (the running maximum)" % F)
    for p in (1, 2, 3):
        rc, out, err, log = st.run(drv, ["offer", p], "offer-p%d" % p, fails=fails)
        if rc != 0:
            continue
        off = st.parse_log(log)["OFFERED"][0]
        want = sb.r1(p, EPS) / (F * a * (1.0 + phi))
        tol = 1e-12 if law == "Stokes" else 1e-7
        key = "Stokes" if law == "Stokes" else "factor"
        worst[key] = max(worst[key], st.rel(off, want))
        if st.rel(off, want) > tol:
            fails.append("F %s p=%d: offer %.16e, expected %.16e (rel %.2e)" % (tag, p, off, want, st.rel(off, want)))
        notices = out.count("is taken at Mach 0")
        if notices != (1 if law == "Carlson-Hoglund" else 0):
            fails.append("N %s p=%d: %d notices of the Mach-0 factor" % (tag, p, notices))
        rc, out, err, log = st.run(drv, ["run", p, repr(off), 1, "OUTPUT/run-p%d.bin" % p], "run-p%d" % p, fails=fails)
        par = st.parse_log(log)["PARCEL"] if rc == 0 else []
        if len(par) != 1:
            fails.append("E %s p=%d: %d parcels after the step" % (tag, p, len(par)))
            continue
        slip = U - par[0]["v"][0]
        err_ = abs(slip - sb.exact_slip(law, d, U, off, gas)) / (U * EPS)
        print("    p=%d: offer %.12e, error / (slip eps) %.4f" % (p, off, err_))
        if not err_ <= 1.0:
            fails.append("E %s p=%d: one step at the offer misses the slip by %.4f eps" % (tag, p, err_))
    os.chdir(here)
print("  offer against r1 / (F a (1 + phi)): largest relative difference %.2e (Stokes), %.2e (with the factor)"
      % (worst["Stokes"], worst["factor"]))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-offer-drag: the offer's drag factor keeps one step's error within the tolerance")

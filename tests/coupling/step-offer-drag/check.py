#!/usr/bin/env python3
"""step-offer-drag: the drag factor of the offer under laws other than Stokes.

One parcel at rest (N 1e-6: no load) in a gas moving along x (tools/make_box_case.py --rho 12 --ug U --no-inlet, at
600 K, mu 1.8e-5), drag law as the leg says, NoHeat (../step-books-ord2/input.ini, gas order 1); `stepdrive offer p`
then `stepdrive run p <offer> 1`, p = 1, 2, 3, in OUTPUT/<leg>/. tools/step_bound.py holds the laws, the factor's
table (the running maximum of 1 + dln(Cd Re)/dln Re, 200 nodes per decade) and the slip's exact decay (RK4).
  F  offer = r1 / (F a (1 + phi)) to 1e-7, a the secant drag rate at the parcel's slip, F the table's value at its
     Reynolds number (Stokes: F = 1, the offer of today to 1e-12); leg sn-1000-o2 at gas order 2 (phi / 8: an
     interior dual cell shares the load among eight cells); legs ch-933 and hd (Carlson-Hoglund and Henderson, Ma
     0.029): F is `stepdrive factor` at the parcel's Reynolds and slip Mach numbers (their table in both, checked
     against the laws in ../step-drag-mach), at least the Mach-0 table's
  H  heat-sn, Schiller-Naumann at Re 1000 with Nu = 2 heat on a gas of conductivity 2 W/m/K: the heat rate b binds
     (b > 1.2 F a): offer = r1 / (b (1 + phi_T)) to 1e-12, b = 12 k / (rho_p c_p d^2): the heat channel takes no F;
     heat-sn-o2 the same at gas order 2 (phi_T / 8)
  E  the slip after one step at the offer against the exact one: |error| / (slip eps) <= 1, eps = 1e-3
     (Schiller-Naumann at Re 10 and 1000, Newton at 1000, Carlson-Hoglund at 933: 0.31 to 0.76; Stokes 0.93 to 0.99;
     the heat-bound legs 0.03 to 0.16)
  K  Morsi-Alexander at Re 1e5: F = 2.1514, the running maximum, not the local 1 + s = 2.0309
  N  no law prints a notice of its factor (the Mach-dependent laws have their table in Re and Ma)
  Z  Carlson-Hoglund without a parcel (pop.txt of its header only): the offer is huge, no notice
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
# leg, drag law, d [m], gas velocity [m/s], gas order, gas conductivity [W/m/K] (None: the deck's), heat law
LEGS = (("stokes", "Stokes", 1.0e-6, 15.0, 1, None, "NoHeat"),
        ("sn-10", "Schiller-Naumann", 1.0e-6, 15.0, 1, None, "NoHeat"),
        ("sn-1000", "Schiller-Naumann", 1.0e-4, 15.0, 1, None, "NoHeat"),
        ("newton", "Newton", 1.0e-4, 15.0, 1, None, "NoHeat"),
        ("ma-1e5", "Morsi-Alexander", 1.0e-3, 150.0, 1, None, "NoHeat"),
        ("ch-933", "Carlson-Hoglund", 1.0e-4, 14.0, 1, None, "NoHeat"),
        ("sn-1000-o2", "Schiller-Naumann", 1.0e-4, 15.0, 2, None, "NoHeat"),
        ("heat-sn", "Schiller-Naumann", 1.0e-4, 15.0, 1, 2.0, "Stokes"),
        ("heat-sn-o2", "Schiller-Naumann", 1.0e-4, 15.0, 2, 2.0, "Stokes"),
        ("hd", "Henderson", 1.0e-4, 14.0, 1, None, "NoHeat"))
MACH = ("Carlson-Hoglund", "Henderson")
fails = []
worst = {"Stokes": 0.0, "factor": 0.0, "heat": 0.0}
drv = os.path.abspath(sys.argv[1])
ini0 = open(os.path.join(HERE, "..", "step-books-ord2", "input.ini")).read()
for k in ("gas-order      = 2", "drag          = Stokes", "heat-transfer = Stokes"):
    assert ini0.count(k) == 1
decks = {}
for tag, law, d, U, order, kl, heat in LEGS:
    if (U, kl) not in decks:
        deck = os.path.join(HERE, "OUTPUT", "deck-u%g%s" % (U, "" if kl is None else "-k%g" % kl))
        os.makedirs(deck, exist_ok=True)
        extra = [] if kl is None else ["--kl", "%g" % kl]
        subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), deck, "--rho", "12",
                        "--ug", "%g" % U, "--no-inlet"] + extra, check=True, stdout=subprocess.DEVNULL)
        for f in ("phase.txt", "properties.dat"):
            os.symlink(os.path.join("..", "..", "..", "..", "common", f), os.path.join(deck, f))
        decks[(U, kl)] = deck
    gas = sb.gas_of(st.read_solfile(os.path.join(decks[(U, kl)], "solfile.tec")))
    tab = sb.factor_table("Wen-Yu" if law == "Carlson-Hoglund" else law)
    Re = gas["rho"] * U * d / gas["mu"]
    F = sb.factor(tab, Re)
    a = sb.drag_rate(law, d, U, gas)
    M = 1.0e-6 * math.pi / 6 * 2950.0 * d ** 3
    phi = M / (gas["rho"] * VCELL) / (8.0 if order == 2 else 1.0)
    b = 12.0 * gas["k"] / (2950.0 * 1250.0 * d * d) if heat == "Stokes" else 0.0
    phiT = M * 1250.0 / (gas["rho"] * VCELL * gas["R"] / (gas["gam"] - 1.0)) / (8.0 if order == 2 else 1.0)
    dd = os.path.join(HERE, "OUTPUT", tag)
    os.makedirs(os.path.join(dd, "OUTPUT"), exist_ok=True)
    ini = ini0.replace("gas-order      = 2", "gas-order      = %d" % order)
    ini = ini.replace("drag          = Stokes", "drag          = %s" % law)
    open(os.path.join(dd, "input.ini"), "w").write(ini.replace("heat-transfer = Stokes", "heat-transfer = %s" % heat))
    open(os.path.join(dd, "pop.txt"), "w").write("material x y z u v w T d N\nA 0.02 0.0255 0.0255  0.0 0.0 0.0  600.0 "
                                                 "%r 1.0e-6\n" % d)
    os.symlink(os.path.abspath(decks[(U, kl)]), os.path.join(dd, "INPUT"))
    here = os.getcwd()
    os.chdir(dd)
    if law in MACH:
        open("points.txt", "w").write("%r %r 1.0\n" % (Re, U / math.sqrt(gas["gam"] * gas["R"] * gas["T"])))
        rc, out, err, log = st.run(drv, ["factor", "points.txt"], "factor", fails=fails)
        F0, F = F, ([float(ln.split()[4]) for ln in log if ln.startswith("FACTOR ")] or [float("nan")])[0]
        if not F >= F0 * (1.0 - 1e-9):
            fails.append("F %s: the factor %.10f below the Mach-0 table's %.10f" % (tag, F, F0))
    print("  %s: %s, d %g m, slip %g m/s, Re %.6g, F %.10f, gas order %d%s" % (tag, law, d, U, Re, F, order,
          "" if not b else ", heat rate %.6e against F a %.6e" % (b, F * a)))
    if b and not b * (1.0 + phiT) > 1.2 * F * a * (1.0 + phi):
        fails.append("H %s: the heat rate %.6e does not bind (F a %.6e)" % (tag, b, F * a))
    if law == "Morsi-Alexander" and abs(F - 2.1514318) > 1e-6:
        fails.append("K: the table's factor %.10f, expected 2.1514318 (the running maximum)" % F)
    for p in (1, 2, 3):
        rc, out, err, log = st.run(drv, ["offer", p], "offer-p%d" % p, fails=fails)
        if rc != 0:
            continue
        off = st.parse_log(log)["OFFERED"][0]
        if b:
            want, tol, key, chk = sb.r1(p, EPS) / (b * (1.0 + phiT)), 1e-12, "heat", "H"
        else:
            want, chk = sb.r1(p, EPS) / (F * a * (1.0 + phi)), "F"
            tol = 1e-12 if law == "Stokes" else 1e-7
            key = "Stokes" if law == "Stokes" else "factor"
        worst[key] = max(worst[key], st.rel(off, want))
        if st.rel(off, want) > tol:
            fails.append("%s %s p=%d: offer %.16e, expected %.16e (rel %.2e)" % (chk, tag, p, off, want,
                                                                                 st.rel(off, want)))
        notices = out.count("is taken at Mach 0") + out.count("Tp/Tg")
        if notices != 0:
            fails.append("N %s p=%d: %d notices of the factor" % (tag, p, notices))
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
# Z: no parcel to rate, no table and no notice
here = os.getcwd()
dd = os.path.join(HERE, "OUTPUT", "empty")
os.makedirs(os.path.join(dd, "OUTPUT"), exist_ok=True)
ini = ini0.replace("gas-order      = 2", "gas-order      = 1")
ini = ini.replace("drag          = Stokes", "drag          = Carlson-Hoglund")
open(os.path.join(dd, "input.ini"), "w").write(ini.replace("heat-transfer = Stokes", "heat-transfer = NoHeat"))
open(os.path.join(dd, "pop.txt"), "w").write("material x y z u v w T d N\n")
os.symlink(os.path.abspath(decks[(14.0, None)]), os.path.join(dd, "INPUT"))
os.chdir(dd)
rc, out, err, log = st.run(drv, ["offer", 1], "offer-p1", fails=fails)
os.chdir(here)
if rc == 0:
    off, n = st.parse_log(log)["OFFERED"][0], out.count("is taken at Mach 0") + out.count("Tp/Tg")
    print("  empty: offer %.6e, %d notice(s)" % (off, n))
    if not off > 1e300 or n != 0:
        fails.append("Z empty: offer %r, %d notices of the factor (expected a huge offer, none)" % (off, n))
print("  offer against its closed form: largest relative difference %.2e (Stokes), %.2e (with the factor), "
      "%.2e (heat)" % (worst["Stokes"], worst["factor"], worst["heat"]))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-offer-drag: the offer's drag factor keeps one step's error within the tolerance")

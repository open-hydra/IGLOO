#!/usr/bin/env python3
"""step-wedge-offer: the drag time of the offer (relaxation_time) on an axisymmetric wedge, on tests/standard/
swirl-wedge's frozen gas (W = OMEGA y_c per cell row), Schiller-Naumann drag, no heat. One parcel of N = 1 (d 0.6 mm)
at x 0.105 + 0.137 dx, r 0.5 + 0.137 dr, azimuth theta_p, moving with v = R(theta_p) (1.05, 0, OMEGA r): the gas of its
cell is (U0, 0, OMEGA y_c(16)) in the meridian plane, the slip at the parcel's azimuth |v - R(theta_p) g_cell|.
  F0, F1, F2  `stepdrive offer 1` at theta_p = 0, 0.4 delta, -0.45 delta: TAU = 1/rt1 of Schiller-Naumann at that slip
     (wedge_tools.tau_sn) to 1e-12 relative; F1, F2: the meridian gas against the parcel's velocity moves it by more
     than 1e-6 (the case can see it)
  F3  `stepdrive midrates 2 0.05` from theta_p = 0.4 delta: the drag time inside step 1 is the stage-1 state's (U1 =
     U0 + dt R(U0) on the gas at the parcel, turned back into the sector by one sector), on the gas of the cell that
     turned state lies in, turned to its azimuth, to 1e-12 relative; the gas of that cell turned to the unturned
     azimuth moves it by more than 1e-6
Usage: check.py <stepdrive>"""
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import wedge_tools as wt  # noqa: E402

D = wt.DELTA
FX, FR = 0.105 + 0.137 * wt.DX, 0.5 + 0.137 * wt.DR
TOL = 1e-12
LINE = re.compile(r"\[stepdrive\] inside step 1: offer, relaxation time\s+(\S+)\s+(\S+)")

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")


def parcel(thp):
    return [FX, FR * math.cos(thp), FR * math.sin(thp)], wt.rot([wt.U0 + 0.05, 0.0, wt.OM * FR], thp)


def tau_at(x, v, az):
    """The drag time on the gas of x's cell (row from x's y) turned to the azimuth az."""
    g = wt.rot([wt.U0, 0.0, wt.OM * wt.y_cell(wt.row(x[1]))], az)
    return wt.tau_sn(math.sqrt(sum((g[i] - v[i]) ** 2 for i in range(3))))


for name, thp in (("F0", 0.0), ("F1", 0.4 * D), ("F2", -0.45 * D)):
    x, v = parcel(thp)
    dd = wt.write_leg(os.path.join(OUT, name), "the offer at theta_p %.4e" % thp, [(x, v, 1.0)],
                      drag="Schiller-Naumann", deck=os.path.join(HERE, "INPUT"))
    rc, out, err, log = wt.leg(drv, dd, ["offer", 1], "offer", fails=fails)
    if rc != 0:
        continue
    tau = wt.parse_log(log, name, fails).get("TAU")
    want, flat = tau_at(x, v, thp), tau_at(x, v, 0.0)
    print("  %s theta_p %+.4e: TAU %r, expected %r (the meridian gas: %r, relative %.1e)" % (
        name, thp, tau, want, flat, abs(flat / want - 1.0)))
    if tau is None or not (abs(tau / want - 1.0) <= TOL):
        fails.append("%s: TAU %r, expected %r" % (name, tau, want))
    if thp != 0.0 and not (abs(flat / want - 1.0) > 1e-6):
        fails.append("%s: the meridian gas gives %r, too close to %r for the case to see it" % (name, flat, want))

# F3
x, v = parcel(0.4 * D)
dt = 0.05
g = wt.gas(x)
r1 = 1.0 / wt.tau_sn(math.sqrt(sum((g[i] - v[i]) ** 2 for i in range(3))))
x1 = [x[i] + dt * v[i] for i in range(3)]
v1 = [v[i] + dt * r1 * (g[i] - v[i]) for i in range(3)]
xf, vf, n = wt.fold(x1, v1)
want, own = tau_at(xf, vf, wt.theta(xf)), tau_at(xf, vf, wt.theta(x1))
dd = wt.write_leg(os.path.join(OUT, "F3"), "the offer inside a step", [(x, v, 1.0)], drag="Schiller-Naumann",
                  deck=os.path.join(HERE, "INPUT"))
rc, out, err, log = wt.leg(drv, dd, ["midrates", 2, dt], "midrates", fails=fails)
if rc == 0:
    m = LINE.search(out)
    tau = float(m.group(2)) if m else None
    print("  F3: the stage-1 state %d sector(s) away, cell row %d: TAU %r, expected %r (the unturned azimuth: %r, "
          "relative %.1e)" % (n, wt.row(xf[1]), tau, want, own, abs(own / want - 1.0)))
    if n != 1:
        fails.append("F3: the stage-1 state is %d sectors away (the case needs 1)" % n)
    if tau is None or not (abs(tau / want - 1.0) <= TOL):
        fails.append("F3: TAU inside step 1 %r, expected %r" % (tau, want))
    if not (abs(own / want - 1.0) > 1e-6):
        fails.append("F3: the unturned azimuth gives %r, too close to %r for the case to see it" % (own, want))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-wedge-offer: the offer's drag time on a wedge, the gas turned to the parcel's azimuth")

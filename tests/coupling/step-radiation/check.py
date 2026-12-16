#!/usr/bin/env python3
"""step-radiation: a time-accurate run with a radiating material ([IGLOO-Phase] emissivity = 0.8), deck A's gas at rest
at 600 K. Two parcels at 300 K, u = 1 m/s, one per cell: 1 mm (N 1e-3) in (1,10,3,3) and 0.5 mm (N 1e-2) in
(1,10,4,3); Stokes drag, Nu = 2. The radiation is linearised in the offer, 4 eps sigma pi d^2 max(T_g, T_p)^3, and
exact in the stage, eps sigma pi d^2 (T_g^4 - T_p^4); the parcels give it to the gas with their heat.
  O  `stepdrive offer 1`: the offer = r1 / max over the cells of max(a (1 + phi), a_T (1 + phi_T)) to 1e-12, with
     a = 18 mu/(rho_p d^2), a_T = (2 k pi d + 4 eps sigma pi d^2 T_g^3)/(m c_p), phi = M/(rho_g V),
     phi_T = phi c_p/c_v (heat-bound with the radiation, drag-bound without: the two offers differ by more than 1e-3)
  T  `stepdrive run 1 1e-2 1`: each parcel's T after one 1-stage step = T0 + (dt Q/m - dt^2 |a|^2/2)/c_p to 1e-12,
     Q = 2 k pi d (T_g - T0) + eps sigma pi d^2 (T_g^4 - T0^4); the radiation's share is above 1e-6 of T
  B  `stepdrive run p 1e-4 10`, p = 1, 2, 3: the books of momentum and energy of gas + parcels to 1e-12 at every step

Usage: check.py <stepdrive>
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

EPS, SIGMA = 0.8, 5.670374419e-8
RHOG, GAM, RG = 1.2, 1.4, 287.0
CV = RG / (GAM - 1.0)
VCELL = 2.5e-3 * 1.0e-2 * 1.0e-2
T0 = 300.0
PARCELS = ((1.0e-3, 1.0e-3), (5.0e-4, 1.0e-2))      # d, N; one per cell
TOL = 1e-3


def rates(d, n, eps):
    m = st.mass(d, 1.0)
    a = 18.0 * st.MU / (st.RHO * d * d)
    aT = (2.0 * st.KG * st.PI * d + 4.0 * eps * SIGMA * st.PI * d * d * max(st.TG, T0) ** 3) / (m * st.CP)
    phi = n * m / (RHOG * VCELL)
    return max(a * (1.0 + phi), aT * (1.0 + phi * st.CP / CV))


def offer(eps, p=1):
    import math
    r1 = min(1.0, (math.factorial(p + 1) * TOL) ** (1.0 / (p + 1)))
    return r1 / max(rates(d, n, eps) for d, n in PARCELS)


fails = []
drv = sys.argv[1]

# O: the offer
want, cold = offer(EPS), offer(0.0)
rc, out, err, log = st.run(drv, ["offer", 1], "offer", fails=fails)
if rc == 0:
    got = st.parse_log(log)["OFFERED"][0]
    print("  offer %.12e (oracle %.12e; without radiation %.12e)" % (got, want, cold))
    if st.rel(got, want) > 1e-12:
        fails.append("O: offer %.16e, expected %.16e (rel %.2e)" % (got, want, st.rel(got, want)))
    if st.rel(want, cold) < 1e-3:
        fails.append("O: the oracle does not see the radiation (%.3e vs %.3e)" % (want, cold))

# T: one 1-stage step
DT1 = 1.0e-2
rc, out, err, log = st.run(drv, ["run", 1, DT1, 1, "OUTPUT/t.bin"], "t", fails=fails)
if rc == 0:
    par = sorted(st.parse_log(log)["PARCEL"], key=lambda r: r["ID"])
    if len(par) != 2:
        fails.append("T: %d parcels logged, expected 2" % len(par))
    for r, (d, n) in zip(par, PARCELS):
        m = st.mass(d, 1.0)
        a = 1.0 / st.tau(d)
        qc = 2.0 * st.KG * st.PI * d * (st.TG - T0)
        qr = EPS * SIGMA * st.PI * d * d * (st.TG ** 4 - T0 ** 4)
        t1 = T0 + (DT1 * (qc + qr) / m - 0.5 * (DT1 * a) ** 2) / st.CP
        share = DT1 * qr / (m * st.CP) / t1
        print("  d=%.1e: T %.12f (oracle %.12f; the radiation's share %.2e)" % (d, r["T"], t1, share))
        if st.rel(r["T"], t1) > 1e-12:
            fails.append("T d=%.1e: T %.16e, expected %.16e (rel %.2e)" % (d, r["T"], t1, st.rel(r["T"], t1)))
        if share < 1e-6:
            fails.append("T d=%.1e: the radiation's share %.2e is below 1e-6" % (d, share))

# B: the books
for p in (1, 2, 3):
    tag = "run-p%d" % p
    rc, out, err, log = st.run(drv, ["run", p, 1.0e-4, 10, "OUTPUT/%s.bin" % tag], tag, fails=fails)
    if rc != 0:
        continue
    lg = st.parse_log(log)
    _, s0 = lg["START"]
    P0, E0 = s0[2:5], s0[5]
    nP0 = sum(x * x for x in P0) ** 0.5
    worst = [0.0, 0.0]
    for (s, row), G in zip(lg["STEP"], lg["BOOK"]):
        P, E = row[3:6], row[6]
        worst[0] = max(worst[0], sum((P[i] + G[i] - P0[i]) ** 2 for i in range(3)) ** 0.5 / nP0)
        worst[1] = max(worst[1], abs(E + G[3] - E0) / abs(E0))
    print("  p=%d: books of P %.3e, of E %.3e (largest over %d steps)" % (p, worst[0], worst[1], len(lg["STEP"])))
    if len(lg["STEP"]) != 10 or worst[0] > 1e-12 or worst[1] > 1e-12:
        fails.append("B p=%d: %d steps, books of P %.3e, of E %.3e (limit 1e-12)" % (p, len(lg["STEP"]), worst[0],
                                                                                   worst[1]))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-radiation: the offer, the stage and the books with a radiating material")

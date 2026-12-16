#!/usr/bin/env python3
"""step-order-slip / step-order-heat: the shared step's order on a frozen gas at rest (Stokes drag, Nu = 2 heat).

Each parcel relaxes as exp(-t/tau) (velocity) and exp(-t/tau_T) (T - T_g), tau and tau_T constants of the parcel.
`stepdrive run p dt N` for p = 1, 2, 3 and (dt, N) = (1e-4, 10), (5e-5, 20), (2.5e-5, 40), t = 1e-3 s.
  E  the exact discrete factor A_p(dt/tau)^N, A_p the order-p Taylor polynomial of exp(-z) (the Shu-Osher rows on a
     linear system), relative 1e-12: the velocity of every leg with slip, T of the zero-slip leg
  O  the error against exp(-t/tau) at successive halvings of dt: ratios in [1.95, 2.05], [3.8, 4.2], [7, 9] for p = 1,
     2, 3 (T of the leg with slip too: its kinetic energy rides in E, so T has no exact discrete factor there)

Usage: check.py <stepdrive>
"""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

CASE = os.path.basename(os.getcwd())
# per case: (ID, leg, quantity) -- quantity 'v' = u_x / u_x0, 'T' = (T - T_g) / (T_0 - T_g); exact = assert E
LEGS = {"step-order-slip": [(1, "a1", "v", True)],
        "step-order-heat": [(1, "a2", "T", True), (2, "a3", "v", True), (2, "a3", "T", False)]}[CASE]
X0 = {"step-order-slip": {1: (1.0, 600.0)}, "step-order-heat": {1: (0.0, 300.0), 2: (5.0, 300.0)}}[CASE]
D = 2.0e-5
WIN = {1: (1.95, 2.05), 2: (3.8, 4.2), 3: (7.0, 9.0)}
RUNS = ((1.0e-4, 10), (5.0e-5, 20), (2.5e-5, 40))

fails = []
drv = sys.argv[1]
val = {}
t_end = 1.0e-3
for p in (1, 2, 3):
    for dt, n in RUNS:
        tag = "run-p%d-n%d" % (p, n)
        rc, out, err, log = st.run(drv, ["run", p, dt, n, "OUTPUT/%s.bin" % tag], tag, fails=fails)
        if rc != 0:
            continue
        lg = st.parse_log(log)
        for par in lg["PARCEL"]:
            u0, T0 = X0[par["ID"]]
            val[(par["ID"], "v", p, n)] = par["v"][0] / u0 if u0 else None
            val[(par["ID"], "T", p, n)] = (par["T"] - st.TG) / (T0 - st.TG) if T0 != st.TG else None
            if st.rel(par["age"], t_end) > 1e-12:
                fails.append("%s: parcel %d of age %.16e, not %g" % (tag, par["ID"], par["age"], t_end))
        if len(lg["PARCEL"]) != len(X0) or lg["FREE"]:
            fails.append("%s: %d parcels in flight, %d free (expected %d, 0)" % (tag, len(lg["PARCEL"]),
                                                                                len(lg["FREE"]), len(X0)))

for pid, leg, q, exact in LEGS:
    tq = st.tau(D) if q == "v" else st.tau_T(D)
    ref = math.exp(-t_end / tq)
    for p in (1, 2, 3):
        errs = []
        for dt, n in RUNS:
            v = val.get((pid, q, p, n))
            if v is None:
                fails.append("%s %s p=%d n=%d: no value" % (leg, q, p, n))
                break
            if exact:
                a = st.amp(p, dt / tq) ** n
                r = st.rel(v, a)
                if r > 1e-12:
                    fails.append("E %s %s p=%d dt=%.1e: %.16e, the exact discrete factor %.16e (rel %.2e)"
                                 % (leg, q, p, dt, v, a, r))
            errs.append(v - ref)
        if len(errs) == 3:
            r1, r2 = errs[0] / errs[1], errs[1] / errs[2]
            lo, hi = WIN[p]
            print("  %s %s p=%d: errors %+.6e %+.6e %+.6e, ratios %.4f %.4f" % (leg, q, p, errs[0], errs[1], errs[2],
                                                                               r1, r2))
            if not (lo <= r1 <= hi and lo <= r2 <= hi):
                fails.append("O %s %s p=%d: ratios %.4f, %.4f outside [%g, %g]" % (leg, q, p, r1, r2, lo, hi))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] %s: the exact discrete factors and the orders 1, 2, 3 of the shared step" % CASE)

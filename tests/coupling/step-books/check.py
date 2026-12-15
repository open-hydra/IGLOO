#!/usr/bin/env python3
"""step-books / step-books-ord2: the books of gas + parcels over shared steps on a frozen gas at rest.

Three parcels (cell X = (10,3,3): 20 um N 2000 and 40 um N 500; cell Y = (40,3,3): 20 um N 100), u = 1 m/s, T = 300 K,
Stokes drag, Nu = 2 heat; `stepdrive run p 1e-4 10` for p = 1, 2, 3. The driver keeps the gas's books G with the same
Shu-Osher rows from gas_rate's totals, so parcels + gas are conserved iff each stage deposits minus the parcels' own
rates at the stage's input state.
  B  |P + G_P - P_0| / |P_0| and |E + G_E - E_0| / |E_0| <= 1e-12 at every step (parcel_totals for the parcels)
  M  the parcels' mass = sum N pi/6 rho d^3 to 1e-14 at START, the same bits at every step
  Z  (order 1) every cell but X and Y holds exactly 0 in the last stage's source
  S  (order 1) the sign: q_x > 0 in X and Y, equal to M v / tau summed over the cell's parcels at the last stage's
     input state (v = A_p^9 S_p, S_p the row's last input factor) to 1e-12; q_y = q_z = 0; q_E < 0; G_x > 0 every step

Usage: check.py <stepdrive>
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

ORD1 = os.path.basename(os.getcwd()) == "step-books"
PARCELS = ((2.0e-5, 2000.0, "X"), (4.0e-5, 500.0, "X"), (2.0e-5, 100.0, "Y"))
CELLS = {"X": (1, 10, 3, 3), "Y": (1, 40, 3, 3)}
DT, NS = 1.0e-4, 10


def last_input(p, z):
    """The factor of the last stage's input state over the step's start state."""
    if p == 1:
        return 1.0
    u1 = 1.0 - z
    if p == 2:
        return u1
    return 1.0 + 0.25 * (u1 - 1.0 - z * u1)


fails = []
drv = sys.argv[1]
m0 = sum(st.mass(d, n) for d, n, _ in PARCELS)
for p in (1, 2, 3):
    tag = "run-p%d" % p
    rc, out, err, log = st.run(drv, ["run", p, DT, NS, "OUTPUT/%s.bin" % tag], tag, fails=fails)
    if rc != 0:
        continue
    lg = st.parse_log(log)
    _, s0 = lg["START"]
    mass0, P0, E0 = s0[1], s0[2:5], s0[5]
    if st.rel(mass0, m0) > 1e-14:
        fails.append("M p=%d: START mass %.16e, expected %.16e" % (p, mass0, m0))
    worst = [0.0, 0.0]
    nP0 = sum(x * x for x in P0) ** 0.5
    for (s, row), G in zip(lg["STEP"], lg["BOOK"]):
        ms, P, E = row[2], row[3:6], row[6]
        if ms != mass0:
            fails.append("M p=%d step %d: mass %.17e, not START's %.17e" % (p, s, ms, mass0))
        eP = sum((P[i] + G[i] - P0[i]) ** 2 for i in range(3)) ** 0.5 / nP0
        eE = abs(E + G[3] - E0) / abs(E0)
        worst = [max(worst[0], eP), max(worst[1], eE)]
        if ORD1 and not G[0] > 0.0:
            fails.append("S p=%d step %d: G_x = %r, not > 0" % (p, s, G[0]))
    print("  p=%d: books of P %.3e, of E %.3e (largest over %d steps)" % (p, worst[0], worst[1], len(lg["STEP"])))
    if len(lg["STEP"]) != NS:
        fails.append("B p=%d: %d steps logged" % (p, len(lg["STEP"])))
    if worst[0] > 1e-12 or worst[1] > 1e-12:
        fails.append("B p=%d: books of P %.3e, of E %.3e above 1e-12" % (p, worst[0], worst[1]))
    if not ORD1:
        continue
    src = {c: q for c, q in lg["SRC"]}
    for c, q in src.items():
        if c not in CELLS.values() and any(x != 0.0 for x in q):
            fails.append("Z p=%d: cell %s holds %r" % (p, c, q))
    for name, cell in CELLS.items():
        q = src.get(cell)
        want = 0.0
        for d, n, cn in PARCELS:
            if cn == name:
                z = DT / st.tau(d)
                want += st.mass(d, n) * st.amp(p, z) ** (NS - 1) * last_input(p, z) / st.tau(d)
        if q is None:
            fails.append("S p=%d: no SRC line for %s" % (p, name))
            continue
        print("  p=%d %s: q_x %.12e (oracle %.12e), q_E %.6e" % (p, name, q[0], want, q[3]))
        if not (q[0] > 0.0 and st.rel(q[0], want) <= 1e-12):
            fails.append("S p=%d %s: q_x %.16e, expected %.16e > 0 (rel %.2e)" % (p, name, q[0], want,
                                                                                 st.rel(q[0], want)))
        if q[1] != 0.0 or q[2] != 0.0 or not q[3] < 0.0:
            fails.append("S p=%d %s: q_y %r, q_z %r (expected 0), q_E %r (expected < 0)" % (p, name, q[1], q[2], q[3]))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] %s: gas + parcels conserve momentum and energy to round-off at every step" % os.path.basename(os.getcwd()))

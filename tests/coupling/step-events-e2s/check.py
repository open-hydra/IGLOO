#!/usr/bin/env python3
"""step-events-e2s: a stage state past a symmetry plane sees the gas of its mirror image (the stage lookup outside the
domain), on deck E2 (300 at y = 0.05), Stokes drag in a gas at rest at T_g.

One parcel at (0.03125, 0.0487, 0.025), v (1, 5, 0), `stepdrive run 2 1e-4 10`: one stage state crosses y = 0.05 and is
looked up in its mirror image, one end-of-step flip. The oracle steps the same rows (step_tools.mirror_leg):
  X  end x, y to 1e-12 m, v to 1e-12 (the gas is uniform: the mirror commutes with the drag)
  B  the books of P_x and E to 1e-12; P_y is not conserved (the plane takes it): (P_y + G_y - P_y0)/|P_y0| equals the
     oracle's to 1e-9 (relative)

Usage: check.py <stepdrive>
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

DT, NS, D, N = 1.0e-4, 10, 2.0e-5, 100.0
X0, V0 = (0.03125, 0.0487), (1.0, 5.0)
fails = []
U, G, P0 = st.mirror_leg(2, DT, NS, X0, V0, D, N, 0.05)
M = st.mass(D, N)
ey_o = (U[3] + G[1] - P0[1]) / abs(P0[1])
rc, out, err, log = st.run(sys.argv[1], ["run", 2, DT, NS, "OUTPUT/e2s.bin"], "run", fails=fails)
if rc == 0:
    lg = st.parse_log(log)
    if len(lg["PARCEL"]) != 1:
        fails.append("%d parcels in flight, %d free (expected 1, 0)" % (len(lg["PARCEL"]), len(lg["FREE"])))
    else:
        p = lg["PARCEL"][0]
        print("  end x %.12e y %.12e v (%.12e, %.12e); oracle %.12e %.12e (%.12e, %.12e)"
              % (p["x"][0], p["x"][1], p["v"][0], p["v"][1], U[0], U[1], U[2] / M, U[3] / M))
        if abs(p["x"][0] - U[0]) > 1e-12 or abs(p["x"][1] - U[1]) > 1e-12:
            fails.append("X end position (%r, %r), the oracle's (%r, %r)" % (p["x"][0], p["x"][1], U[0], U[1]))
        if st.rel(p["v"][0], U[2] / M) > 1e-12 or st.rel(p["v"][1], U[3] / M) > 1e-12:
            fails.append("X end velocity (%r, %r), the oracle's (%r, %r)" % (p["v"][0], p["v"][1], U[2] / M, U[3] / M))
    _, s0 = lg["START"]
    Pm0, E0 = s0[2:5], s0[5]
    (s, row), Gb = lg["STEP"][-1], lg["BOOK"][-1]
    P, E = row[3:6], row[6]
    ex = max(abs(r[1][3] + g[0] - Pm0[0]) / abs(Pm0[0]) for r, g in zip(lg["STEP"], lg["BOOK"]))
    eE = max(abs(r[1][6] + g[3] - E0) / abs(E0) for r, g in zip(lg["STEP"], lg["BOOK"]))
    ey = (P[1] + Gb[1] - Pm0[1]) / abs(Pm0[1])
    print("  books: P_x %.3e, E %.3e; (P_y + G_y - P_y0)/|P_y0| = %.12e (oracle %.12e)" % (ex, eE, ey, ey_o))
    if ex > 1e-12 or eE > 1e-12:
        fails.append("B books of P_x %.3e, of E %.3e above 1e-12" % (ex, eE))
    if st.rel(ey, ey_o) > 1e-9:
        fails.append("B the P_y book %.12e, the oracle's %.12e (rel %.2e)" % (ey, ey_o, st.rel(ey, ey_o)))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-events-e2s: the stage state past the plane looked up in its mirror image")

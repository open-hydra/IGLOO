#!/usr/bin/env python3
"""
inlet-delta -- the inlets 411 and 413: a 401 and a 403 whose field 2 is the injection length delta.

drag-stokes's box and gas (uniform, u_g = 10 m/s along +x, T_g = 600 K, Stokes drag) with the inlet rows of
make_fixture.py: row j = 1 411 (delta = 1.0e-3 m), row 2 401 (kV = 0.1), rows 3-4 413 (delta = 2.0e-4 m and
2.0e-3 m, Tp = 350 K), row 5 403 (kV = 0.5, Tp = 350 K). One parcel per cell (N_inj = 1).

The oracle is the closed form of a particle released at rest in a uniform gas under Stokes drag, dv/dt = (u_g - v)/tau,
tau = rho_p d^2/(18 mu), over the distance delta: the speed ratio K = v/u_g solves -ln(1 - K) - K = delta/(u_g tau)
(bisection here, independent of the solver's march in W). The 401 and 403 rows start at kV u_g.

Gates
  D1  each parcel's first row: u = K u_g on the 411/413 rows (3.441801, 1.660799, 4.590494 m/s), kV u_g on the
      401/403 rows (1 and 5 m/s), v = w = 0, T = 600 K (411/401, kT = 1) or 350 K (413/403), x = 0; to the F12.6
      print plus the march's error (5e-7 + 1e-7 m/s)
  D2  drag-stokes's Stokes closed form x(u) anchored at each parcel's first row, with its tolerance; v = w = 0 on
      every row
  D3  25 exits, every one at x = 0.15; each exit record's mdot (read by its header name) that of its row: the 401
      inlet's on rows 1-2 (411 a 401: one value), gp A = 2.0e-4 kg/s on rows 3-5, to the E13.6 print
  D4  the run log counts the 15 cells of codes 411/413 once, and no parcel started without its speed ratio
"""
import importlib.util
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TESTS = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(TESTS, "tools"))
import datcols  # noqa: E402

spec = importlib.util.spec_from_file_location("drag_stokes_check", os.path.join(TESTS, "standard", "drag-stokes", "check.py"))
DS = importlib.util.module_from_spec(spec)
spec.loader.exec_module(DS)

TRAJ = "OUTPUT/trajectories-A.dat"
OUTLOC = "OUTPUT/outloc-A.dat"
LOG = "run_out.txt"
DY = 0.01                              # the box's rows: Ly / Ny = 0.05 / 5
U_G = DS.U_G
TAU = DS.TAU
# row j -> (code, kV, delta or None, Tp): the inputs of make_fixture.py
ROW = {1: (411, None, 1.0e-3, 600.0), 2: (401, 0.1, None, 600.0),
       3: (413, None, 2.0e-4, 350.0), 4: (413, None, 2.0e-3, 350.0), 5: (403, 0.5, None, 350.0)}
AREA = 1.0e-4                          # inlet facelet dy * dz
HALF = 0.5e-6                          # F12.6 half-unit
TOL_U = HALF + 1.0e-7                  # the print, then the march (quadrature and bisection, ~1e-9 of u_g)
N_PARCELS = 25
X_OUT = 0.15
SETUP = "[IGLOO] injection length delta (codes 411/413) on 15 inlet cells"
FALLBACK = "411/413 inlet given the speed ratio 1, no march over delta"


def closed_k(g):
    """K of -ln(1 - K) - K = g, by bisection."""
    lo, hi = 0.0, 1.0 - 1.0e-16
    for _ in range(200):
        k = 0.5 * (lo + hi)
        if -math.log(1.0 - k) - k < g:
            lo = k
        else:
            hi = k
    return 0.5 * (lo + hi)


def start_speed(j):
    code, kv, delta, tp = ROW[j]
    if delta:
        return U_G * closed_k(delta / (U_G * TAU))
    return kv * U_G


def fail(msg):
    print(f"[FAIL] {msg}")
    return 1


def main():
    rc = 0
    try:
        rows = datcols.rows(TRAJ)
        ex = datcols.rows(OUTLOC)
    except (FileNotFoundError, ValueError) as e:
        return fail(str(e))
    parts = {}
    for r in rows:
        parts.setdefault(r["ID"], []).append(r)
    row_of = {}
    for pid, pr in parts.items():
        pr.sort(key=lambda r: r["time"])
        row_of[pid] = int(pr[0]["Y"] / DY) + 1

    # D1: the injection speed ----------------------------------------------------------------------------------------
    bad, worst = [], 0.0
    for pid, pr in sorted(parts.items()):
        j = row_of[pid]
        u0, tp = start_speed(j), ROW[j][3]
        f = pr[0]
        worst = max(worst, abs(f["U"] - u0))
        if not (f["time"] == 0.0 and abs(f["X"]) <= HALF and abs(f["U"] - u0) <= TOL_U and abs(f["V"]) <= HALF
                and abs(f["W"]) <= HALF and abs(f["T"] - tp) <= HALF):
            bad.append(f"ID {pid} (row {j}): x={f['X']:.6f} u=({f['U']:.6f}, {f['V']:.6f}, {f['W']:.6f}) "
                       f"T={f['T']:.6f}, expected u=({u0:.6f}, 0, 0) T={tp:.6f}")
    if bad or len(parts) != N_PARCELS:
        rc |= fail(f"D1 {len(bad)} of {len(parts)} parcels do not start at their inlet's speed: {bad[:3]}")
    else:
        speeds = ", ".join(f"{start_speed(j):.6f}" for j in sorted(ROW))
        print(f"D1 the parcels of rows 1-5 start at u = {speeds} m/s; worst |u - u0| = {worst:.2e} "
              f"(tol {TOL_U:.1e}) PASS")

    # D2: the Stokes relaxation from each parcel's own anchor --------------------------------------------------------
    worst, nviol, verified = (0.0, ""), 0, 0
    for pid, pr in sorted(parts.items()):
        pr = sorted(pr, key=lambda r: r["X"])
        xa, va = pr[0]["X"], pr[0]["U"]
        npts, ok = 0, True
        for r in pr:
            if abs(r["V"]) > DS.TOL_TRANSVERSE or abs(r["W"]) > DS.TOL_TRANSVERSE:
                print(f"[FAIL] D2 ID={pid}: transverse velocity ({r['V']:.2e}, {r['W']:.2e})")
                nviol += 1; ok = False; break
            if not (va - 1e-9 <= r["U"] <= DS.WIN_HI):
                continue
            tol = DS.HALF_ULP * (2.0 + abs(DS.dxdv(r["U"])) + abs(DS.dxdv(va))) + DS.INT_FLOOR
            res = abs(r["X"] - DS.x_pred(r["U"], xa, va))
            npts += 1
            if res / tol > worst[0]:
                worst = (res / tol, f"ID={pid} u={r['U']:.4f} resid={res:.3e} tol={tol:.3e}")
            if res > tol:
                print(f"[FAIL] D2 ID={pid} u={r['U']:.4f}: |x - x_pred| = {res:.3e} > {tol:.3e}")
                nviol += 1; ok = False
        if ok and npts >= DS.MIN_PTS:
            verified += 1
    if nviol or verified != N_PARCELS:
        rc |= fail(f"D2 {nviol} violation(s); {verified} of {N_PARCELS} parcels verified on the closed form")
    else:
        print(f"D2 all {N_PARCELS} parcels relax on the Stokes closed form from their own anchor; worst "
              f"resid/tol = {worst[0]:.3f} ({worst[1]}) PASS")

    # D3: the exits and their mass flow ------------------------------------------------------------------------------
    out = [r for r in ex if abs(r["X"] - X_OUT) <= HALF]
    m401 = sorted({r["mdot"] for r in ex if row_of.get(r["ID"]) in (1, 2)})
    bad = [r for r in ex if row_of.get(r["ID"]) in (3, 4, 5)
           and not abs(r["mdot"] - 2.0 * AREA) <= 0.5e-6 * 2.0 * AREA * (1.0 + 1.0e-9)]
    if len(ex) != N_PARCELS or len(out) != N_PARCELS or len(m401) != 1 or bad:
        rc |= fail(f"D3 {len(ex)} exits, {len(out)} at x = {X_OUT} (expected {N_PARCELS}); rows 1-2 mdot {m401} "
                   f"(expected one value); {len(bad)} exits of rows 3-5 off gp A")
    else:
        print(f"D3 {N_PARCELS} exits, every one at x = {X_OUT}; rows 1-2 (411, 401) at one mdot {m401[0]:.6E} kg/s, "
              f"rows 3-5 (413, 403) at gp A = {2.0 * AREA:.6E} kg/s PASS")

    # D4: the run log ------------------------------------------------------------------------------------------------
    try:
        log = open(LOG, errors="replace").read()
    except FileNotFoundError:
        log = ""
    if log.count(SETUP) != 1 or FALLBACK in log:
        rc |= fail(f"D4 the setup line {SETUP!r} appears {log.count(SETUP)} time(s) (expected 1); fallback line "
                   f"{'present' if FALLBACK in log else 'absent'} (expected absent)")
    else:
        print("D4 the log counts the 15 cells of codes 411/413 once; every parcel had its speed ratio PASS")

    print("\n[PASS] inlet-delta: field 2 of a 411/413 inlet, delta, sets its parcels' injection speed" if rc == 0
          else "\n[FAIL] inlet-delta violation(s) -- see above.")
    return rc


if __name__ == "__main__":
    sys.exit(main())

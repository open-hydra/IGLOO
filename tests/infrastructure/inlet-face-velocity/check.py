#!/usr/bin/env python3
"""
inlet-face-velocity -- a 401/411 parcel starts from the gas velocity of the face, a 403 parcel from that of its cell.

drag-stokes's box with the gas u = U0 + A_U x (cell centres), v = V0, w = 0 (make_fixture.py): the least-squares
extrapolation to the inlet face x = 0, the one that gives mdotGas (initMdotGas), holds u_face = (U0, V0, 0) =
(8, 3, 0) m/s, the injection cell (8.125, 3, 0) m/s. Inlet rows j = 1..5: 401 kV = 0.5 normal; 401 kV = 0.5 with
alpha = 0.3 rad, beta = 0; 411 delta = 1e-3 m normal; 411 delta = 5e-3 m normal; 403 gp = 2, kV = 0.5, Tp = 600 K
normal. One parcel per cell (N_inj = 1), Stokes drag.

Oracle, on the reference velocity u_ref (the face's on 401/411, the cell's on 403) and U = |u_ref|:
  401 normal:  kV u_ref                                 (4, 1.5, 0)
  401 angles:  kV U (cos alpha cos beta, sin alpha cos beta, sin beta)
  411 normal:  K u_ref, K of -ln(1 - K) - K = delta/(U tau), tau = rho_p d^2/(18 mu) (Stokes, bisection here)
  403 normal:  kV u_cell                                (4.0625, 1.5, 0): the cell's, unchanged
Gates
  F1  each parcel's first row: (u, v, w) of its row's oracle, T = 600 K, x = 0; to the F12.6 print plus 1e-7 m/s
  F2  the parcels of rows 1-4 carry the 401 mass flow of the face, krho' |mdotGas|, mdotGas = rho U0 A (the
      formula untouched), each exit record's mdot to the E13.6 print; rows 5 gp A = 2.0e-4 kg/s
  F3  the run log counts the 10 cells of code 411 once and holds no line of parcels given the ratio 1
RED on a solver whose 401/411 reference is the injection cell's gas velocity: rows 1-4 start from (8.125, 3, 0) m/s,
F1 fails on 20 of 25 parcels (row 1 at (4.0625, 1.5, 0)).
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import datcols  # noqa: E402

TRAJ = "OUTPUT/trajectories-A.dat"
OUTLOC = "OUTPUT/outloc-A.dat"
LOG = "run_out.txt"
DY = 0.01                              # rows along y: Ly / Ny = 0.05 / 5
U0, A_U, V0, DX = 8.0, 100.0, 3.0, 0.15 / 60
U_FACE = (U0, V0, 0.0)
U_CELL = (U0 + A_U * 0.5 * DX, V0, 0.0)
RHO_G, MU, RHO_P, D_P = 1.2, 1.8e-5, 2950.0, 2.0 * 5.945e-6
TAU = RHO_P * D_P ** 2 / (18.0 * MU)
KRHO = 5.1515151515151525e-01          # field 1 of the 401/411 rows (make_box_case.py's krho/(1 - krho_tot))
AREA = 1.0e-4                          # inlet facelet dy * dz
KV, ALPHA, BETA = 0.5, 0.3, 0.0
ROW = {1: ("401", KV), 2: ("401a", KV), 3: ("411", 1.0e-3), 4: ("411", 5.0e-3), 5: ("403", KV)}
HALF = 0.5e-6                          # F12.6 half-unit
TOL_U = HALF + 1.0e-7                  # the print, then the march (~1e-9 of U)
N_PARCELS = 25
SETUP = "[IGLOO] injection length delta (codes 411/413) on 10 inlet cells"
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


def e13(m):
    """Half a unit of the last digit of m printed E13.6 (mantissa 0.dddddd), and a margin for the area's rounding."""
    return 0.5e-6 * 10.0 ** math.floor(math.log10(m) + 1.0) * 1.01


def start_velocity(j):
    kind, f2 = ROW[j]
    if kind == "401":
        return tuple(f2 * c for c in U_FACE)
    if kind == "401a":
        s = f2 * math.sqrt(sum(c * c for c in U_FACE))
        return (s * math.cos(BETA) * math.cos(ALPHA), s * math.cos(BETA) * math.sin(ALPHA), s * math.sin(BETA))
    if kind == "411":
        u = math.sqrt(sum(c * c for c in U_FACE))
        k = closed_k(f2 / (u * TAU))
        return tuple(k * c for c in U_FACE)
    return tuple(f2 * c for c in U_CELL)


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

    # F1: the injection velocity -------------------------------------------------------------------------------------
    bad, worst = [], 0.0
    for pid, pr in sorted(parts.items()):
        j = row_of[pid]
        u0 = start_velocity(j)
        f = pr[0]
        got = (f["U"], f["V"], f["W"])
        err = max(abs(a - b) for a, b in zip(got, u0))
        worst = max(worst, err)
        if not (f["time"] == 0.0 and abs(f["X"]) <= HALF and err <= TOL_U and abs(f["T"] - 600.0) <= HALF):
            bad.append(f"ID {pid} (row {j}): x={f['X']:.6f} u=({got[0]:.6f}, {got[1]:.6f}, {got[2]:.6f}) "
                       f"T={f['T']:.6f}, expected u=({u0[0]:.6f}, {u0[1]:.6f}, {u0[2]:.6f})")
    if bad or len(parts) != N_PARCELS:
        rc |= fail(f"F1 {len(bad)} of {len(parts)} parcels do not start at their inlet's velocity: {bad[:3]}")
    else:
        vs = "; ".join("(" + ", ".join(f"{c:.6f}" for c in start_velocity(j)) + ")" for j in sorted(ROW))
        print(f"F1 the parcels of rows 1-5 start at {vs} m/s; worst |u - u0| = {worst:.2e} (tol {TOL_U:.1e}) PASS")

    # F2: the mass flow ----------------------------------------------------------------------------------------------
    m401 = KRHO * RHO_G * U0 * AREA
    bad = [r for r in ex if (row_of.get(r["ID"]) in (1, 2, 3, 4) and not abs(r["mdot"] - m401) <= e13(m401))
           or (row_of.get(r["ID"]) == 5 and not abs(r["mdot"] - 2.0 * AREA) <= e13(2.0 * AREA))]
    if len(ex) != N_PARCELS or bad:
        rc |= fail(f"F2 {len(ex)} exits (expected {N_PARCELS}); {len(bad)} off their row's mass flow "
                   f"({m401:.6E} kg/s on rows 1-4, {2.0 * AREA:.6E} on row 5): {[(r['ID'], r['mdot']) for r in bad[:3]]}")
    else:
        print(f"F2 {N_PARCELS} exits; rows 1-4 at krho' rho U0 A = {m401:.6E} kg/s, row 5 at gp A = {2.0 * AREA:.6E} "
              "kg/s PASS")

    # F3: the run log ------------------------------------------------------------------------------------------------
    try:
        log = open(LOG, errors="replace").read()
    except FileNotFoundError:
        log = ""
    if log.count(SETUP) != 1 or FALLBACK in log:
        rc |= fail(f"F3 the setup line {SETUP!r} appears {log.count(SETUP)} time(s) (expected 1); fallback line "
                   f"{'present' if FALLBACK in log else 'absent'} (expected absent)")
    else:
        print("F3 the log counts the 10 cells of code 411 once; every parcel had its speed ratio PASS")

    print("\n[PASS] inlet-face-velocity: a 401/411 parcel starts from the face's gas velocity, a 403 from its cell's"
          if rc == 0 else "\n[FAIL] inlet-face-velocity violation(s) -- see above.")
    return rc


if __name__ == "__main__":
    sys.exit(main())

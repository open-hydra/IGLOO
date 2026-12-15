#!/usr/bin/env python3
"""
solid-box-dcell -- print-dcell = 1 writes a trajectory row at every cell crossing and nowhere else, also when the
nucleation ends a segment inside a cell.

solid-box's case (bc.txt, properties.dat, the box gas symlinked) with T-nuc chosen from the closed form so that the
nucleation point x_n lies DELTA = 10 um (20 print quanta) before a crossing: the face x = 15 dx at gas order 1 (this
run), the dual face x = 15.5 dx at gas order 2 (the sibling check.py runs into ref-ord2/ with the IGLOO_EXE executable,
its phase.txt written here). The solver step that crosses that face crosses x_n too: the crossing refines the step (a
retry, its end capped at 20 refined steps), the refined steps meet the nucleation first, and the event ends the
segment inside the cell, short of its own end -- a capped segment, which is not residency. Such a segment crosses no
cell, so it writes no row.

Gates (each run)
  N1  every parcel's rows are its injection row, its crossings and its exit row: the first row at x = 0, the last at
      the outlet x = 0.15 m, the x of the rows strictly increasing, every row between on a crossing within half the
      F12.6 quantum -- gas order 1: the faces x = k dx, all 59, so 61 rows; gas order 2: every dual face
      x = (k + 1/2) dx once (all 60) and, where the parcel's dual cell touches the block boundary, faces x = k dx
  N2  the nucleation fell in the cell transit before the crossing: every parcel's first plateau row (|T - T_m| within
      half the print, f > 0) is at that crossing, x_n + DELTA, with f = f0 + s DELTA within the print and the chord of
      a refined step (s DELTA is 17 times that bound), and its last liquid row is the crossing before
"""
import math
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import datcols  # noqa: E402

IGLOO = os.environ.get("IGLOO_EXE", os.path.abspath(os.path.join(HERE, "..", "..", "..", "bin", "IGLOO")))
TRAJ, EXIT = os.path.join("OUTPUT", "trajectories-A.dat"), os.path.join("OUTPUT", "outloc-A.dat")

# ---- known inputs (SI), as solid-box's oracle -------------------------------------------------
T_G, U_G, K_G = 600.0, 10.0, 0.026
RHO_P, C_L, D_P = 2950.0, 1250.0, 30.0e-6
T_0, H_FUS, T_M, NU = 4.0 * T_G, 1.07e6, 2327.0, 2.0
LX, NX = 0.15, 60
DX = LX / NX
M_P = RHO_P * math.pi / 6.0 * D_P**3
L_L = U_G * C_L * RHO_P * D_P**2 / (6.0 * NU * K_G)
S_PL = NU * K_G * math.pi * D_P * (T_M - T_G) / (M_P * H_FUS * U_G)    # plateau slope df/dx [1/m]
DELTA = 1.0e-5                                   # x_n before the crossing [m]
FACE = {1: 15.0 * DX, 2: 15.5 * DX}             # the crossing after x_n, per gas order


def t_nuc(order):
    """T-nuc that puts the nucleation point at FACE - DELTA (liquid relaxation from T_0 at x = 0)."""
    return T_G + (T_0 - T_G) * math.exp(-(FACE[order] - DELTA) / L_L)


HALF_ULP = 0.5e-6                                # F12.6 on X and T, F10.6 on f
# f printed, plus s times the x print, plus the event located on the chord of a refined step: the retry's steps are at
# most a tenth of the crossing step, itself at most a cell transit (solid-box E6 with dx/10 for dx)
TOL_F = HALF_ULP + S_PL * HALF_ULP + S_PL * (DX / 10.0)**2 / (8.0 * L_L)


def phase_line(order):
    return "A 1 T-melt=2327 T-nuc=%.10g h-fus=1.07e6 cp-solid=600" % t_nuc(order)


def run_o2():
    """The sibling at gas order 2 in ref-ord2/: this case's INPUT linked but phase.txt, its T-nuc for the dual face."""
    ref = os.path.join(HERE, "ref-ord2")
    if os.environ.get("IGLOO_REUSE_SIBLING") == "1":
        ok = os.path.isdir(os.path.join(ref, "OUTPUT"))
        return ref, (0 if ok else "IGLOO_REUSE_SIBLING=1 and no ref-ord2/OUTPUT")
    shutil.rmtree(ref, ignore_errors=True)
    os.makedirs(os.path.join(ref, "OUTPUT"))
    os.makedirs(os.path.join(ref, "INPUT"))
    for f in ("bc.txt", "properties.dat", "solfile.tec"):
        os.symlink(os.path.realpath(os.path.join(HERE, "INPUT", f)), os.path.join(ref, "INPUT", f))
    with open(os.path.join(ref, "INPUT", "phase.txt"), "w") as fh:
        fh.write("condensed-dispersed\n" + phase_line(2) + "\n")
    ini = open(os.path.join(HERE, "input.ini")).read()
    ini, n = re.subn(r"(?m)^gas-order\s*=.*$", "gas-order    = 2", ini)
    if n != 1:
        return ref, "input.ini has no single gas-order line"
    open(os.path.join(ref, "input.ini"), "w").write(ini)
    with open(os.path.join(ref, "run_out.txt"), "w") as out, open(os.path.join(ref, "run_err.txt"), "w") as err:
        r = subprocess.run([IGLOO], cwd=ref, stdout=out, stderr=err)
    return ref, r.returncode


def on_grid(x, step):
    return abs(x - round(x / step) * step) <= HALF_ULP


def check(run, order):
    """N1 and N2 on one run: (failures, parcels, rows, worst N2 |f - (f0 + s (x - x_n))|)."""
    fails, worst = [], 0.0
    zones = datcols.parcel_zones(os.path.join(run, TRAJ))
    exits = {r["ID"]: r for r in datcols.rows(os.path.join(run, EXIT))}
    if len(zones) != 25 or any(z["image"] for z in zones):
        return [f"N1 {len(zones)} trajectory zones (25 parcels, no image expected)"], len(zones), 0, worst
    duals = [(k + 0.5) * DX for k in range(NX)]
    x_n = FACE[order] - DELTA
    f0 = C_L * (T_M - t_nuc(order)) / H_FUS
    nrows = 0
    for z in zones:
        pid, rows = z["id"], z["rows"]
        nrows += len(rows)
        xs = [r["X"] for r in rows]
        tag = f"order {order} ID {pid}"
        ex = exits.get(pid)
        if ex is None or abs(ex["X"] - LX) > HALF_ULP:
            fails.append(f"N1 {tag}: no exit record at the outlet")
            continue
        if abs(xs[0]) > HALF_ULP or abs(xs[-1] - LX) > HALF_ULP or any(b <= a for a, b in zip(xs, xs[1:])):
            fails.append(f"N1 {tag}: rows from x = {xs[0]:.6f} to {xs[-1]:.6f}, increasing "
                         f"{all(b > a for a, b in zip(xs, xs[1:]))} (0 to {LX} expected)")
            continue
        inner = xs[1:-1]
        if order == 1:
            off = [x for x in inner if not on_grid(x, DX)]
            if off or len(rows) != NX + 1:
                fails.append(f"N1 {tag}: {len(rows)} rows ({NX + 1} expected), {len(off)} off the faces, "
                             f"first {off[:1]}")
                continue
        else:
            off = [x for x in inner if not on_grid(x, DX / 2)]
            missing = [x for x in duals if not any(abs(x - y) <= HALF_ULP for y in inner)]
            if off or missing:
                fails.append(f"N1 {tag}: {len(off)} rows off the crossings (first {off[:1]}), "
                             f"{len(missing)} dual faces without a row (first {missing[:1]})")
                continue
        plat = [i for i, r in enumerate(rows) if abs(r["T"] - T_M) <= HALF_ULP and r["f"] > 0.0]
        if not plat:
            fails.append(f"N2 {tag}: no plateau row")
            continue
        i = plat[0]
        x1, f1 = rows[i]["X"], rows[i]["f"]
        fx = f0 + S_PL * (x1 - x_n)
        worst = max(worst, abs(f1 - fx))
        if abs(x1 - FACE[order]) > HALF_ULP or abs(f1 - fx) > TOL_F or rows[i - 1]["f"] != 0.0:
            fails.append(f"N2 {tag}: first plateau row x = {x1:.6f} (crossing {FACE[order]:.6f}), "
                         f"f = {f1:.6f} against {fx:.6f} (tol {TOL_F:.2e}), the row before f = {rows[i - 1]['f']}")
    return fails, len(zones), nrows, worst


def main():
    rc = 0
    tok = re.search(r"T-nuc=(\S+)", open(os.path.join(HERE, "INPUT", "phase.txt")).read())
    if not tok or abs(float(tok.group(1)) - t_nuc(1)) > 1.0e-6:
        print(f"[FAIL] INPUT/phase.txt T-nuc {tok.group(1) if tok else None} is not the closed form's "
              f"{t_nuc(1):.10g} (x_n = {FACE[1] - DELTA:.6f} m)")
        return 1
    ref, code = run_o2()
    if code != 0:
        print(f"[FAIL] the gas order 2 sibling: {code}")
        return 1
    for order, run in ((1, "."), (2, ref)):
        fails, n, m, worst = check(run, order)
        for f in fails[:5]:
            print(f"[FAIL] {f}")
        if fails:
            print(f"N1/N2 gas order {order}: {len(fails)} of {n} parcels fail FAIL")
            rc = 1
        else:
            print(f"N1 gas order {order}: {n} parcels, {m} rows, each at the injection, a crossing or the exit PASS")
            print(f"N2 gas order {order}: every parcel nucleates {DELTA:.0e} m before x = {FACE[order]:.6f}, its first "
                  f"plateau row there, f within {worst:.1e} of f0 + s DELTA (tol {TOL_F:.2e}) PASS")
    print("\n[PASS] solid-box-dcell" if rc == 0 else "\n[FAIL] solid-box-dcell violation(s) -- see above.")
    return rc


if __name__ == "__main__":
    sys.exit(main())

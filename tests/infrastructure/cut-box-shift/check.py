#!/usr/bin/env python3
"""
cut-box-shift -- drag-stokes's box (G, block 1) cut by an owner block H = x in [20.3 dx, 30.3 dx] (block 2, 10 x 5 x 5
cells, faces 1 and 2 on the cut): G's cell 21 open 0.3 merged with cell 20 (the group's holder), 22-30 retired, 31 open
0.7. A parcel enters H inside G's cut cell 21: the step that ends inside H ends the segment there (in flight) and the
owner rule hands the parcel to H; it leaves H through H's face 2 (105) into G's cut cell 31.

Oracle per owner cell, closed form (drag-stokes's physics: uniform gas, Stokes drag, every parcel stays in its (j, k)
row, so its flow rate cancels): the x-momentum source of an owner cell over the composite's is
    Fx(cell) / Fx(composite) = [v(x_out) - v(x_in)] / (25 [v(0.15) - v(x0)])
over the owner cell's open x-range (G's cell i: [i - 1, i] dx; the group of cells 20 and 21: [19, 20.3] dx; H's cell
i: [19.3 + i, 20.3 + i] dx; G's cell 31: [30.3, 31] dx), v(x) the Stokes relaxation from v(x0) = kV u_g at the
injection point x0 = 1e-8 m (the face centre moved 1e-8 m inside, initialization.f90):
    x(v) = x0 - u_g tau ln((v - u_g)/(v0 - u_g)) - tau (v - v0),   tau = rho_p d^2 / (18 mu)

Targets
  E1  the set-up line (1 pair, 50 facelets 105, 0 106, 50 cut cells, 25 groups, 225 retired cells)
  K1  the crossings line: 25 entries into H, 25 exits from it, 0 retired, 0 lost
  S1  every owner cell's share of the composite against the closed form, to TOL_SHARE; H's share printed
  S2  G's retired cells (22-30) 0 in every field; the group's other member (cell 21) 0 in source.tec, and its
      euler1.tec fields equal to its holder's (cell 20)
  S3  the deposited composite: raw = final (no smoothing)
  R1  print-dcell = 1: every parcel's trajectory rows are its injection row, a row at each cell it leaves and its exit
      row, nothing else, within half the F12.6 quantum: G's faces x = k dx (k = 1..20), the owner entry x = 20.3 dx
      (the step from the cut cell 21 into H, a crossing), H's faces x = (20.3 + i) dx (i = 1..10, the last its 105
      face 2), G's faces x = 31..59 dx and the outlet: 62 rows per parcel
Controls: 25 exits at x = 0.15; no stuck, no-progress or maxIter line.

TOL_SHARE is 100 times the floor the same oracle has on the box as one block (make_cut_case.twin, this input.ini)
run by the binary without the tracking on a cut-overlap mesh (ifx 2023.1.0) at gas order 1: 8.667e-9 (check.py
--floor <run dir>; a segment ends up to 1e-8 m past the face it crosses). The cut run measured 8.667e-9 too. The
in-flight test off leaves H's share 14.9 % short and H's cell 1 at 0.28 of its value. R1 is RED when the owner entry
counts a crossing without its row: 61 rows on each of the 25 parcels, x = 20.3 dx missing.
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import cut_case_check as cc  # noqa: E402
import datcols  # noqa: E402

SETUP = (" [IGLOO] cut-overlap: 1 pair(s), 50 owner facelets (105), 0 cut-block facelets (106), 50 cut cells "
         "(25 groups), 225 retired cells")
MU, RHO_P, D_P, U_G, KV = 1.8e-5, 2950.0, 1.189e-5, 10.0, 0.1
TAU = RHO_P * D_P ** 2 / (18.0 * MU)
X0, V0 = 1.0e-8, KV * U_G
DX, LX = 0.0025, 0.15
N_ROWS = 25
TOL_SHARE = 8.7e-7
HALF_ULP = 0.5e-6        # F12.6 on X
#> The crossings of every parcel, in order: G's faces, the owner entry on the piece's plane, H's faces, G's faces
FACES = ([k * DX for k in range(1, 21)] + [20.3 * DX] + [(20.3 + i) * DX for i in range(1, 11)]
         + [k * DX for k in range(31, 60)])
EULER = ("rho<sub>p", "u<sub>p", "v<sub>p", "w<sub>p", "T<sub>p", "n<sub>p")


def x_of_v(v):
    return X0 - U_G * TAU * math.log((v - U_G) / (V0 - U_G)) - TAU * (v - V0)


def v_of_x(x):
    """The closed form inverted: bisection on [v0, u_g), then Newton to round-off."""
    if x <= X0:
        return V0
    lo, hi = V0, U_G - 1.0e-15 * U_G
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if x_of_v(mid) < x:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 4.0e-16 * U_G:
            break
    v = 0.5 * (lo + hi)
    for _ in range(3):
        dxdv = U_G * TAU / (U_G - v) - TAU
        v -= (x_of_v(v) - x) / dxdv
    return v


def share(x_in, x_out):
    return (v_of_x(x_out) - v_of_x(x_in)) / (N_ROWS * (v_of_x(LX) - V0))


def ranges_cut():
    """(zone, i, x_in, x_out) of every owner cell holding a source."""
    out = []
    for i in range(1, 61):
        if i == 20:
            out.append((0, i, 19 * DX, 20.3 * DX))
        elif i == 31:
            out.append((0, i, 30.3 * DX, 31 * DX))
        elif not 21 <= i <= 30:
            out.append((0, i, max(X0, (i - 1) * DX), i * DX))
    for i in range(1, 11):
        out.append((1, i, (19.3 + i) * DX, (20.3 + i) * DX))
    return out


def residual(zs, cells):
    """Worst |share - oracle| over the cells and rows, the source summed over the cells, H's share."""
    tot = sum(sum(z[3]["Fx"]) for z in zs)
    worst, h = 0.0, 0.0
    for zi, i, a, b in cells:
        want = share(a, b)
        for k in range(1, 6):
            for j in range(1, 6):
                got = cc.cell(zs[zi], "Fx", i, j, k) / tot
                worst = max(worst, abs(got - want))
                if zi == 1:
                    h += got
    return worst, tot, h


def fail(msg):
    print(f"[FAIL] {msg}")
    return 1


def rows_at_crossings(path):
    """R1: (parcels whose rows are not the injection row, FACES and the exit row; parcels; the faces missing)."""
    zones = datcols.parcel_zones(path)
    want = [0.0] + FACES + [LX]
    bad, missing = 0, {}
    for z in zones:
        xs = [r["X"] for r in z["rows"]]
        if len(xs) == len(want) and all(abs(a - b) <= HALF_ULP for a, b in zip(xs, want)):
            continue
        bad += 1
        for w in want:
            if not any(abs(x - w) <= HALF_ULP for x in xs):
                key = f"{w / DX:.1f} dx"
                missing[key] = missing.get(key, 0) + 1
    return bad, len(zones), missing


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--floor":
        _, zs = cc.zones(os.path.join(sys.argv[2], "OUTPUT", "source.tec"))
        cells = [(0, i, max(X0, (i - 1) * DX), i * DX) for i in range(1, 61)]
        worst, tot, _ = residual(zs, cells)
        print(f"floor of the per-cell oracle on the one-block run {sys.argv[2]}: {worst:.3e} (Fx total {tot:.15e})")
        return 0
    rc = 0
    log = open("run_out.txt").read()
    lines = [ln for ln in log.split("\n") if cc.SETUP.search(ln)]
    if lines != [SETUP]:
        rc |= fail(f"E1 set-up line {lines!r}, expected [{SETUP!r}]")
    else:
        print("E1 the cut file is read: 25 groups, 225 retired cells PASS")
    k1 = cc.crossings(log)
    if k1 != (25, 25, 0, 0):
        rc |= fail(f"K1 crossings {k1}, expected (25 entries, 25 exits, 0 retired or handed, 0 lost)")
    else:
        print("K1 25 entries into the owner block, 25 exits from it, 0 retired, 0 lost PASS")
    ex = cc.exits("OUTPUT/outloc-A.dat")
    if len(ex) != N_ROWS or any(abs(r[0] - LX) > 1.0e-6 for r in ex):
        rc |= fail(f"C1 {len(ex)} exits, expected {N_ROWS} at x = {LX}")
    hits = len(cc.STUCK.findall(log))
    if hits:
        rc |= fail(f"C2 run_out.txt holds {hits} stuck / no-progress / maxIter lines")

    _, zs = cc.zones(os.path.join("OUTPUT", "source.tec"))
    worst, tot, h = residual(zs, ranges_cut())
    hwant = sum(share((19.3 + i) * DX, (20.3 + i) * DX) for i in range(1, 11)) * N_ROWS
    if worst > TOL_SHARE:
        rc |= fail(f"S1 an owner cell's share {worst:.3e} from the closed form (bound {TOL_SHARE:.1e}); H's share "
                   f"{h:.9f}, closed form {hwant:.9f}")
    else:
        print(f"S1 every owner cell's share of the composite on the closed form to {worst:.3e} (bound "
              f"{TOL_SHARE:.1e}); H's share {h:.9f}, closed form {hwant:.9f} PASS")

    bad = []
    names, ze = cc.zones(os.path.join("OUTPUT", "euler1.tec"))
    for k in range(1, 6):
        for j in range(1, 6):
            for i in range(22, 31):
                for z in (zs[0], ze[0]):
                    bad += [(n, i, j, k) for n in z[3] if n != "cut_class" and cc.cell(z, n, i, j, k) != 0.0]
            bad += [("source " + n, 21, j, k) for n in zs[0][3] if n != "cut_class" and cc.cell(zs[0], n, 21, j, k) != 0.0]
            bad += [("euler " + n, 21, j, k) for n in EULER if cc.cell(ze[0], n, 21, j, k) != cc.cell(ze[0], n, 20, j, k)]
    if bad:
        rc |= fail(f"S2 {len(bad)} cell values off, first {bad[:4]}")
    else:
        print("S2 retired cells 0; the group's other member 0 in source.tec, its holder's values in euler1.tec PASS")

    comp = cc.composite(log)
    if comp is None or comp[0] != comp[1]:
        rc |= fail(f"S3 composite raw and final {comp}")
    else:
        print("S3 the deposited composite: raw = final PASS")

    bad, n, missing = rows_at_crossings(os.path.join("OUTPUT", "trajectories-A.dat"))
    if n != N_ROWS or bad:
        rc |= fail(f"R1 {bad} of {n} parcels with rows off their crossings (expected {N_ROWS} parcels, "
                   f"{len(FACES) + 2} rows each); missing rows (face: parcels) {missing}")
    else:
        print(f"R1 print-dcell = 1: {n} parcels, {len(FACES) + 2} rows each, at the injection, every crossing (the owner "
              f"entry x = 20.3 dx included) and the exit PASS")
    if rc == 0:
        print("\n[PASS] cut-box-shift")
    return rc


if __name__ == "__main__":
    sys.exit(main())

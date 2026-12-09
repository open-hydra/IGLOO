#!/usr/bin/env python3
"""
cut-box-cross -- drag-stokes's box (G, block 1) cut by an owner block H = x in [20 dx, 30 dx] on G's grid lines
(block 2, 10 x 5 x 5 cells, faces 1 and 2 on the cut): G's cells 21-30 retired, 20 and 31 cut and wholly open. Every
parcel crosses G -> H -> G. H's nodes are G's bit for bit, so the box as one block written the same way
(make_cut_case.twin, this input.ini, run by check.py into ref-1blk/) is its twin: the owner rule changes the block a
parcel is tracked in, not its trajectory.

Targets
  E1  the cut file is read: the set-up line (1 pair, 50 facelets 105, 0 facelets 106, 50 cut cells, 0 groups,
      250 retired cells)
  K1  the crossings line: 25 entries into the owner block, 25 exits from it, 0 parcels located in a retired cell
      that H does not hold or handed to H at a 106 facelet, 0 lost
  K2  the block-change line: 25 through the connected cell (the exits through H's 105 face 2), 25 through the block
      sweep (each entry: the step out of G's cell 20 lands in its retired cell 21, the owner rule gives it to H)
  X1  the twin: trajectory rows away from x = 20 dx and 30 dx (0.050000, 0.075000) and the exit records equal as
      sorted multisets
  F1  source.tec and euler1.tec per owner cell against the twin's box cell (G's cell i is box cell i, H's cell i is
      box cell 20 + i) to 1e-12 of each field's scale; G's retired cells (21-30) exactly 0 in every field; the
      cut_class column 1 on G's cells 20 and 31, 2 on 21-30, 0 elsewhere and on H
  F2  what the parcels lost: the deposited composite (mass, momentum, energy) of the run log, raw equal to final (no
      smoothing), against the twin's source summed over the box, to 1e-12 of its sum of |S| per component
Controls
  C1  25 exits, every one at x = 0.15
  C2  no stuck, no-progress or maxIter line
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import cut_case_check as cc  # noqa: E402

IGLOO = cc.igloo_exe(HERE)
SETUP = (" [IGLOO] cut-overlap: 1 pair(s), 50 owner facelets (105), 0 cut-block facelets (106), 50 cut cells "
         "(0 groups), 250 retired cells")
CHANGES = (" [IGLOO] block changes: 25 via the connected cell, 25 via the block sweep, 0 rim exits; "
           "stencil refreshed on a block change at a boundary entry: 0")
N_EXITS, X_OUT = 25, 0.15
PLANES = ("0.050000", "0.075000")
OFF_H, RETIRED, CUT = 20, range(21, 31), (20, 31)
TOL_FIELD = 1.0e-12
SOURCE = ("wdot(A)", "Fx", "Fy", "Fz", "E")


def fail(msg):
    print(f"[FAIL] {msg}")
    return 1


def fields(f, ref):
    """F1 on one field file: (rc, worst residual over the field scales)."""
    rc, worst = 0, 0.0
    names, z = cc.zones(os.path.join("OUTPUT", f))
    _, one = cc.zones(os.path.join(ref, "OUTPUT", f))
    if len(z) != 2 or len(one) != 1 or "cut_class" not in names:
        return fail(f"F1 {f}: {len(z)} zones and {'a' if 'cut_class' in names else 'no'} cut_class column here, "
                    f"{len(one)} zones in the twin"), 0.0
    G, H, B = z[0], z[1], one[0]
    for name in B[3]:
        scale = max(abs(v) for v in B[3][name]) or 1.0
        for k in range(1, 6):
            for j in range(1, 6):
                for i in range(1, 61):
                    g = cc.cell(G, name, i, j, k)
                    if i in RETIRED:
                        if g != 0.0:
                            rc |= fail(f"F1 {f} {name}: G's retired cell ({i},{j},{k}) holds {g:.6e}")
                        continue
                    w = abs(g - cc.cell(B, name, i, j, k)) / scale
                    worst = max(worst, w)
                    if w > TOL_FIELD:
                        rc |= fail(f"F1 {f} {name}: G's cell ({i},{j},{k}) {w:.3e} of the scale from the twin")
                for i in range(1, 11):
                    w = abs(cc.cell(H, name, i, j, k) - cc.cell(B, name, OFF_H + i, j, k)) / scale
                    worst = max(worst, w)
                    if w > TOL_FIELD:
                        rc |= fail(f"F1 {f} {name}: H's cell ({i},{j},{k}) {w:.3e} of the scale from the twin")
    bad = 0
    for k in range(1, 6):
        for j in range(1, 6):
            for i in range(1, 61):
                want = 2 if i in RETIRED else (1 if i in CUT else 0)
                bad += cc.cell(G, "cut_class", i, j, k) != want
            for i in range(1, 11):
                bad += cc.cell(H, "cut_class", i, j, k) != 0
    if bad:
        rc |= fail(f"F1 {f}: {bad} cells with a wrong cut_class")
    return rc, worst


def main():
    rc = 0
    log = open("run_out.txt").read()
    lines = [ln for ln in log.split("\n") if cc.SETUP.search(ln)]
    if lines != [SETUP]:
        rc |= fail(f"E1 set-up line {lines!r}, expected [{SETUP!r}]")
    else:
        print("E1 the cut file is read: 50 facelets 105, 50 cut cells, 250 retired cells PASS")

    k1 = cc.crossings(log)
    if k1 != (25, 25, 0, 0):
        rc |= fail(f"K1 crossings {k1}, expected (25 entries, 25 exits, 0 retired or handed, 0 lost)")
    else:
        print("K1 25 entries into the owner block, 25 exits from it, 0 retired, 0 lost PASS")
    lines = [ln for ln in log.split("\n") if "block changes" in ln]
    if lines != [CHANGES]:
        rc |= fail(f"K2 block-change line {lines!r}, expected [{CHANGES!r}]")
    else:
        print("K2 25 block changes through the connected cell (exits), 25 through the block sweep (entries) PASS")

    ex = cc.exits("OUTPUT/outloc-A.dat")
    out = [r for r in ex if abs(r[0] - X_OUT) < 1.0e-6]
    if len(ex) != N_EXITS or len(out) != N_EXITS:
        rc |= fail(f"C1 {len(ex)} exits, {len(out)} at x = {X_OUT} (expected {N_EXITS})")
    else:
        print(f"C1 {N_EXITS} exits, every one at x = {X_OUT} PASS")
    hits = len(cc.STUCK.findall(log))
    if hits:
        rc |= fail(f"C2 run_out.txt holds {hits} stuck / no-progress / maxIter lines")
    else:
        print("C2 no stuck, no-progress or maxIter line in run_out.txt PASS")

    ref, code = cc.run_twin(HERE, IGLOO)
    if code != 0:
        return rc | fail(f"X1 the twin exited {code}")
    same = True
    for f, skip in (("trajectories-A.dat", PLANES), ("outloc-A.dat", ())):
        a = cc.rows(os.path.join("OUTPUT", f), skip)
        b = cc.rows(os.path.join(ref, "OUTPUT", f), skip)
        if a != b:
            same = False
            rc |= fail(f"X1 {f} differs from the twin: {len(set(a) ^ set(b))} distinct rows ({len(a)} against {len(b)})")
    if same:
        print("X1 the twin: trajectory rows away from x = 0.05 and 0.075 and the exit records equal as sorted "
              "multisets PASS")

    worst = 0.0
    r1 = 0
    for f in ("source.tec", "euler1.tec"):
        r, w = fields(f, ref)
        r1 |= r
        worst = max(worst, w)
    rc |= r1
    if r1 == 0:
        print(f"F1 source and euler1 per owner cell equal the twin's box cells, worst {worst:.3e} of the field "
              f"scale; retired cells 0; cut_class as the mesh PASS")

    comp = cc.composite(log)
    _, one = cc.zones(os.path.join(ref, "OUTPUT", "source.tec"))
    if comp is None:
        rc |= fail("F2 no single deposited-composite line in run_out.txt")
    else:
        raw, final = comp
        worst, ok = 0.0, raw == final
        if not ok:
            rc |= fail(f"F2 raw {raw} and final {final} differ with the smoothing off")
        for n, name in enumerate(SOURCE):
            vals = one[0][3][name]
            tot, l1 = sum(vals), sum(abs(v) for v in vals)
            w = abs(raw[n] - tot) / l1 if l1 > 0.0 else abs(raw[n])
            worst = max(worst, w)
            if w > TOL_FIELD:
                ok = False
                rc |= fail(f"F2 {name}: composite {raw[n]:.15e} against the twin's {tot:.15e} ({w:.3e} of sum |S|)")
        if ok:
            print(f"F2 the deposited composite: raw = final, the twin's totals to {worst:.3e} of sum |S| PASS")

    if rc == 0:
        print("\n[PASS] cut-box-cross")
    return rc


if __name__ == "__main__":
    sys.exit(main())

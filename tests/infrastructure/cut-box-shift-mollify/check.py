#!/usr/bin/env python3
"""
cut-box-shift-mollify -- cut-box-shift (H = x in [20.3 dx, 30.3 dx] cuts drag-stokes's box) with the field mollifier
at its default (8 passes). The smoothing stops at the cut: every face of a retired cell is closed and H has no link to
G, so each part is smoothed alone and nothing is gained or lost.

Targets
  M1  the deposited composite of the run log (mass, momentum, energy): final = raw to 1.1e-13 of each component's
      |raw| (a zero component stays zero)
  M2  Fx summed over H's cells equal to the same sum of the run without smoothing (this input.ini with mollify =
      off, run by check.py into ref-nomollify/) to 1.1e-13 relative
  M3  G's retired cells (22-30) 0 in every field; the groups' other member (cell 21) 0 in source.tec and its
      holder's values (cell 20) in euler1.tec
  K1  the crossings line: 25 entries, 25 exits, 0 retired, 0 lost
1.1e-13: a deposit's round-off (1.1e-15) times 100, the bound of the smoothing legs of test_mollify_blocks; the
measured composite residual is 3.0e-15 (ifx 2023.1.0). RED with the faces of retired cells left open: the final composite
falls short of the raw one by 1.3e-3 of |raw| and 1350 values of the retired cells are not 0 (the smoothing leaks into
them); M2 still holds.
"""
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import cut_case_check as cc  # noqa: E402

IGLOO = cc.igloo_exe(HERE)
TOL = 1.1e-13
EULER = ("rho<sub>p", "u<sub>p", "v<sub>p", "w<sub>p", "T<sub>p", "n<sub>p")


def fail(msg):
    print(f"[FAIL] {msg}")
    return 1


def run_unsmoothed():
    ref = os.path.join(HERE, "ref-nomollify")
    shutil.rmtree(ref, ignore_errors=True)
    os.makedirs(os.path.join(ref, "OUTPUT"))
    os.symlink(os.path.join("..", "INPUT"), os.path.join(ref, "INPUT"))
    ini = open(os.path.join(HERE, "input.ini")).read()
    ini = re.sub(r"(?m)^mollify\s*=.*$", "mollify     = off", ini)
    with open(os.path.join(ref, "input.ini"), "w") as f:
        f.write(ini)
    with open(os.path.join(ref, "run_out.txt"), "w") as out, open(os.path.join(ref, "run_err.txt"), "w") as err:
        r = subprocess.run([IGLOO], cwd=ref, stdout=out, stderr=err)
    return ref, r.returncode


def main():
    rc = 0
    log = open("run_out.txt").read()
    comp = cc.composite(log)
    if comp is None:
        rc |= fail("M1 no single deposited-composite line")
    else:
        raw, final = comp
        worst = 0.0
        for n in range(5):
            d = abs(final[n] - raw[n])
            if raw[n] == 0.0:
                if final[n] != 0.0:
                    rc |= fail(f"M1 component {n + 1}: raw 0, final {final[n]:.3e}")
                continue
            worst = max(worst, d / abs(raw[n]))
        if worst > TOL:
            rc |= fail(f"M1 the composite moved by {worst:.3e} of |raw| in the smoothing (raw {raw}, final {final})")
        elif rc == 0:
            print(f"M1 the deposited composite: final = raw to {worst:.3e} of |raw| PASS")
    k1 = cc.crossings(log)
    if k1 != (25, 25, 0, 0):
        rc |= fail(f"K1 crossings {k1}, expected (25, 25, 0, 0)")
    else:
        print("K1 25 entries, 25 exits, 0 retired, 0 lost PASS")

    _, zs = cc.zones(os.path.join("OUTPUT", "source.tec"))
    ref, code = run_unsmoothed()
    if code != 0:
        return rc | fail(f"M2 the run without smoothing exited {code}")
    _, z0 = cc.zones(os.path.join(ref, "OUTPUT", "source.tec"))
    h, h0 = sum(zs[1][3]["Fx"]), sum(z0[1][3]["Fx"])
    d = abs(h - h0) / abs(h0)
    if d > TOL:
        rc |= fail(f"M2 Fx over H's cells {h:.15e} smoothed, {h0:.15e} unsmoothed ({d:.3e} relative)")
    else:
        print(f"M2 Fx over H's cells equal to the unsmoothed run's to {d:.3e} relative PASS")

    bad = []
    _, ze = cc.zones(os.path.join("OUTPUT", "euler1.tec"))
    for k in range(1, 6):
        for j in range(1, 6):
            for i in range(22, 31):
                for z in (zs[0], ze[0]):
                    bad += [(n, i, j, k) for n in z[3] if n != "cut_class" and cc.cell(z, n, i, j, k) != 0.0]
            bad += [("source " + n, 21, j, k) for n in zs[0][3] if n != "cut_class" and cc.cell(zs[0], n, 21, j, k) != 0.0]
            bad += [("euler " + n, 21, j, k) for n in EULER if cc.cell(ze[0], n, 21, j, k) != cc.cell(ze[0], n, 20, j, k)]
    if bad:
        rc |= fail(f"M3 {len(bad)} cell values off, first {bad[:4]}")
    else:
        print("M3 retired cells 0; the group's other member 0 in source.tec, its holder's values in euler1.tec PASS")
    if rc == 0:
        print("\n[PASS] cut-box-shift-mollify")
    return rc


if __name__ == "__main__":
    sys.exit(main())

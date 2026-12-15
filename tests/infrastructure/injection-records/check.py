#!/usr/bin/env python3
"""
injection-records -- OUTPUT/injection-<mat>.dat: the state of every injected parcel at injection.

wall-flux's box (INPUT symlinked) and its five assigned NoDrag/NoHeat streams; material A in two groups, B in one,
every group injecting every stream. out-injection is on by default.

Gates
  I0  the run ends normally
  I1  injection-<mat>.dat: variables X Y Z U V W T d_p m_p mdot npdot ID; one zone per group, five records each
  I2  every record = its stream's [IGLOO-BC] position, velocity, temperature, diameter and flow; m_p = pi/6 rho d^3,
      npdot = mdot/m_p; ID = the stream's (2e-6: the F12.6 and E13.6 prints)
  I3  ref-off/ (out-injection = off): no injection file, the same exit records
"""
import configparser
import math
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import datcols  # noqa: E402

IGLOO = os.environ.get("IGLOO_EXE", os.path.abspath(os.path.join(HERE, "..", "..", "..", "bin", "IGLOO")))
MATS = ("A", "B")
RHO = {"A": 2950.0, "B": 1000.0}         # two-mat's properties.dat: constant densities
NAMES = ["X", "Y", "Z", "U", "V", "W", "T", "d<sub>p", "m<sub>p", "mdot", "npdot", "ID"]
REL_DAT = 2.0e-6


def fail(msg):
    print(f"[FAIL] {msg}")
    return 1


def floats(cfg, key):
    return [float(v) for v in cfg.get("IGLOO-BC", key).split()]


def groups():
    with open(os.path.join(HERE, "INPUT", "phase.txt")) as fh:
        lines = [ln.split() for ln in fh.read().splitlines()[1:] if ln.strip()]
    return {ln[0]: int(ln[1]) for ln in lines}


def exits(case):
    return {m: sorted(tuple(r.values()) for r in datcols.rows(os.path.join(case, "OUTPUT", f"outloc-{m}.dat")))
            for m in MATS}


def main():
    rc = 0
    cfg = configparser.ConfigParser(inline_comment_prefixes=(";",))
    cfg.read(os.path.join(HERE, "input.ini"))
    ngr = groups()
    log = open(os.path.join(HERE, "run_out.txt")).read()
    err = open(os.path.join(HERE, "run_err.txt")).read() if os.path.exists(os.path.join(HERE, "run_err.txt")) else ""
    if "Stop condition" not in log or err.strip():
        rc |= fail("I0 the run did not end normally")
    else:
        print("I0 the run ends normally PASS")

    cols = [floats(cfg, k) for k in ("x", "y", "z", "up", "vp", "wp")]
    mdot = floats(cfg, "mdot")
    d, temp = floats(cfg, "diam")[0], floats(cfg, "temp0")[0]
    ns = len(mdot)
    for m in MATS:
        try:
            zones = datcols.zones(os.path.join(HERE, "OUTPUT", f"injection-{m}.dat"))
        except (OSError, ValueError) as e:
            rc |= fail(f"I1 injection-{m}.dat: {e}")
            continue
        if [datcols.group(q["title"]) for q in zones] != list(range(1, ngr[m] + 1)) \
                or any(q["names"] != NAMES or len(q["rows"]) != ns for q in zones):
            rc |= fail("I1 injection-%s.dat: zones %s" % (m, [(q["title"], q["names"], len(q["rows"])) for q in zones]))
            continue
        print(f"I1 injection-{m}.dat: X Y Z U V W T d_p m_p mdot npdot ID, {ngr[m]} group zone(s) x {ns} records PASS")
        mp = math.pi / 6.0 * RHO[m] * d ** 3
        worst, ids = 0.0, True
        for q in zones:
            for s, r in enumerate(q["rows"]):
                ids = ids and r["ID"] == s + 1
                ref = [c[s] for c in cols] + [temp, d, mp, mdot[s], mdot[s] / mp]
                worst = max(worst, max(abs(r[k] - b) / max(abs(b), 1.0e-3) for k, b in zip(NAMES[:11], ref)))
        if worst > REL_DAT or not ids:
            rc |= fail(f"I2 injection-{m}.dat: worst {worst:.2e}, IDs in stream order {ids}")
        else:
            print(f"I2 injection-{m}.dat: every record = its stream's [IGLOO-BC] state, m_p, npdot, ID: worst "
                  f"{worst:.1e} <= {REL_DAT:.0e} PASS")

    ref = os.path.join(HERE, "ref-off")
    shutil.rmtree(ref, ignore_errors=True)
    os.makedirs(os.path.join(ref, "OUTPUT"))
    os.symlink(os.path.join(HERE, "INPUT"), os.path.join(ref, "INPUT"))
    with open(os.path.join(HERE, "input.ini")) as fh:
        text = fh.read()
    with open(os.path.join(ref, "input.ini"), "w") as fh:
        fh.write(text.replace("print-dcell = 1\n", "print-dcell = 1\nout-injection = off\n"))
    with open(os.path.join(ref, "run_out.txt"), "w") as out, open(os.path.join(ref, "run_err.txt"), "w") as errf:
        code = subprocess.run([IGLOO], cwd=ref, stdout=out, stderr=errf).returncode
    extra = [f for f in os.listdir(os.path.join(ref, "OUTPUT")) if f.startswith("injection")]
    if code or extra or "out-injection = off" not in open(os.path.join(ref, "input.ini")).read() \
            or exits(ref) != exits(HERE):
        rc |= fail(f"I3 out-injection = off: exit {code}, files {extra}, or different exit records")
    else:
        print("I3 out-injection = off: no injection file, the same exit records PASS")

    if rc:
        print("[FAIL] injection-records violation(s) -- see above.")
    return rc


if __name__ == "__main__":
    sys.exit(main())

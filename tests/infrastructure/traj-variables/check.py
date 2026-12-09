#!/usr/bin/env python3
"""
traj-variables -- the column groups of the trajectory, scatter and snapshot rows ([IGLOO-IO] traj-variables).

tab-e2e's case (INPUT symlinked): a uniform gas (rho 1.2 kg/m^3, 50 m/s along x, 300 K, mu 1.8e-5 Pa s, k 0.026
W/(m K), gamma 1.4, R 287 J/(kg K)), one TAB material (rho_p 1000, sigma 0.072, mu-liq 1e-3), Schiller-Naumann,
Ranz-Marshall. traj-variables = all, stokes-length = 0.01, out-time = on, time-end = 0.01.

Gates
  T0  the run ends normally
  T1  the headers: X Y Z U V W T d_p m_p ID, [time | weight], St Re_p Ma_p Nu We Oh in the three files (the scatter
      weight last)
  T2  every row of the three files: St = rho_p d^2 |u_g|/(18 mu_g L), Re_p = rho_g s d/mu_g, Ma_p = s/sqrt(gamma R T_g),
      Nu = 2 + 0.6 Re_p^1/2 Pr^1/3, We = rho_g s^2 d/sigma, Oh = mu_p/sqrt(rho_p sigma d), from the row's own U V W and
      d_p (s the slip); rows with s < 1 m/s only bounded (the F12.6 print of U)
  T3  ref-default/ (the key absent): X Y Z U V W T d_p m_p ID time, and each file the bytes of this run's without the
      adim columns
  T4  ref-none/ (traj-variables = none): X Y Z d_p m_p ID [time | weight], the same values
  T5  ref-cell/ (traj-variables = adim, no stokes-length): X Y Z d_p m_p ID time St Re_p Ma_p (no Nu without thermo,
      We Oh kept), St = this run's times one ratio L/edge on every row
"""
import math
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import datcols  # noqa: E402

IGLOO = os.environ.get("IGLOO_EXE", os.path.abspath(os.path.join(HERE, "..", "..", "..", "bin", "IGLOO")))
RHOG, UG, TG, MUG, KG, GAM, RGAS = 1.2, 50.0, 300.0, 1.8e-5, 0.026, 1.4, 287.0
RHOP, SIGMA, MUP, LST = 1000.0, 0.072, 1.0e-3, 0.01
PR = MUG * GAM * RGAS / ((GAM - 1.0) * KG)
BASE = ["X", "Y", "Z", "U", "V", "W", "T", "d<sub>p", "m<sub>p", "ID"]
ADIM = ["St", "Re<sub>p", "Ma<sub>p", "Nu", "We", "Oh"]
FILES = {"trajectories": ["time"], "snapshot": ["time"], "scatter": []}   # the tail between ID and adim
REL = 2.0e-5                             # E13.6 prints of d and of the numbers
W_AD = 13                                # an adim column's width


def fail(msg):
    print(f"[FAIL] {msg}")
    return 1


def names(kind, cols, adim):
    tail = FILES[kind]
    return cols + tail + adim + (["weight"] if kind == "scatter" else [])


def path(case, kind):
    return os.path.join(case, "OUTPUT", f"{kind}-A.dat")


def run_sibling(name, edit):
    ref = os.path.join(HERE, name)
    shutil.rmtree(ref, ignore_errors=True)
    os.makedirs(os.path.join(ref, "OUTPUT"))
    os.symlink(os.path.join(HERE, "INPUT"), os.path.join(ref, "INPUT"))
    with open(os.path.join(HERE, "input.ini")) as fh:
        text = fh.read()
    with open(os.path.join(ref, "input.ini"), "w") as fh:
        fh.write(edit(text))
    with open(os.path.join(ref, "run_out.txt"), "w") as out, open(os.path.join(ref, "run_err.txt"), "w") as err:
        r = subprocess.run([IGLOO], cwd=ref, stdout=out, stderr=err)
    return ref, r.returncode


def drop_line(text, key):
    return "".join(ln for ln in text.splitlines(keepends=True) if not ln.startswith(key))


def expected(r):
    s = math.sqrt((UG - r["U"]) ** 2 + r["V"] ** 2 + r["W"] ** 2)
    d = r["d<sub>p"]
    re = RHOG * s * d / MUG
    return s, {"St": RHOP * d * d * UG / (18.0 * MUG * LST), "Re<sub>p": re, "Ma<sub>p": s / math.sqrt(GAM * RGAS * TG),
               "Nu": 2.0 + 0.6 * math.sqrt(re) * PR ** (1.0 / 3.0), "We": RHOG * s * s * d / SIGMA,
               "Oh": MUP / math.sqrt(RHOP * SIGMA * d)}


def strip_adim(line, kind):
    """A data row without its six adim columns (before the scatter weight)."""
    body = line.rstrip("\n")
    if kind == "scatter":
        return body[:-(len(ADIM) + 1) * W_AD] + body[-W_AD:]
    return body[:-len(ADIM) * W_AD]


def main():
    rc = 0
    log = open(os.path.join(HERE, "run_out.txt")).read()
    err = open(os.path.join(HERE, "run_err.txt")).read() if os.path.exists(os.path.join(HERE, "run_err.txt")) else ""
    if "Stop condition" not in log or err.strip():
        rc |= fail("T0 the run did not end normally")
    else:
        print("T0 the run ends normally PASS")

    # T1, T2 ---------------------------------------------------------------------------------------------------------
    rows = {}
    for kind in FILES:
        try:
            zs = datcols.zones(path(HERE, kind))
        except (OSError, ValueError) as e:
            return rc | fail(f"T1 {kind}-A.dat: {e}")
        want = names(kind, BASE, ADIM)
        if not zs or any(z["names"] != want for z in zs):
            return rc | fail(f"T1 {kind}-A.dat: variables {zs[0]['names'] if zs else None}")
        rows[kind] = [r for z in zs for r in z["rows"]]
    print("T1 trajectories, snapshot, scatter: X Y Z U V W T d_p m_p ID, [time], St Re_p Ma_p Nu We Oh, [weight] PASS")
    for kind in FILES:
        worst, n, nslow = 0.0, 0, 0
        for r in rows[kind]:
            s, exp = expected(r)
            for q in ("St", "Oh"):
                worst = max(worst, abs(r[q] - exp[q]) / exp[q])
            if s < 1.0:
                nslow += 1
                continue
            n += 1
            for q in ("Re<sub>p", "Ma<sub>p", "Nu", "We"):
                worst = max(worst, abs(r[q] - exp[q]) / exp[q])
        if worst > REL or n == 0:
            rc |= fail(f"T2 {kind}: worst {worst:.2e} over {n} rows")
        else:
            print(f"T2 {kind}: the six numbers of {n} rows (St, Oh of {nslow} more) from the row's state: worst "
                  f"{worst:.1e} <= {REL:.0e} PASS")

    # T3 -------------------------------------------------------------------------------------------------------------
    ref, code = run_sibling("ref-default", lambda t: drop_line(drop_line(t, "traj-variables"), "stokes-length"))
    bad = [] if code == 0 else [f"exit {code}"]
    for kind in FILES:
        if bad:
            break
        mine = open(path(HERE, kind)).read().splitlines()
        theirs = open(path(ref, kind)).read().splitlines()
        if datcols.zones(path(ref, kind))[0]["names"] != names(kind, BASE, []) or len(mine) != len(theirs):
            bad.append(f"{kind}: header or {len(theirs)} lines for {len(mine)}")
            continue
        diff = sum(1 for a, b in zip(mine, theirs)
                   if not a.lstrip().lower().startswith(("variables", "zone")) and strip_adim(a, kind) != b)
        if diff:
            bad.append(f"{kind}: {diff} rows differ")
    if bad:
        rc |= fail(f"T3 the key absent: {bad}")
    else:
        print("T3 the key absent: the default columns, each file this run's bytes without the adim columns PASS")

    # T4 -------------------------------------------------------------------------------------------------------------
    ref, code = run_sibling("ref-none", lambda t: drop_line(t, "stokes-length").replace("traj-variables = all",
                                                                                         "traj-variables = none"))
    bad = [] if code == 0 else [f"exit {code}"]
    keep = ["X", "Y", "Z", "d<sub>p", "m<sub>p", "ID"]
    for kind in FILES:
        if bad:
            break
        zs = datcols.zones(path(ref, kind))
        got = [r for z in zs for r in z["rows"]]
        cols = names(kind, keep, [])
        if zs[0]["names"] != cols or len(got) != len(rows[kind]) \
                or any(a[c] != b[c] for a, b in zip(got, rows[kind]) for c in cols):
            bad.append(kind)
    if bad:
        rc |= fail(f"T4 traj-variables = none: {bad}")
    else:
        print("T4 traj-variables = none: X Y Z d_p m_p ID [time | weight], the same values PASS")

    # T5 -------------------------------------------------------------------------------------------------------------
    ref, code = run_sibling("ref-cell", lambda t: drop_line(t, "stokes-length").replace("traj-variables = all",
                                                                                         "traj-variables = adim"))
    try:
        zs = datcols.zones(path(ref, "trajectories"))
        got = [r for z in zs for r in z["rows"]]
        want = ["X", "Y", "Z", "d<sub>p", "m<sub>p", "ID", "time", "St", "Re<sub>p", "Ma<sub>p", "We", "Oh"]
        ratios = [g["St"] / r["St"] for g, r in zip(got, rows["trajectories"])]
        spread = (max(ratios) - min(ratios)) / max(ratios)
        if code or zs[0]["names"] != want or len(got) != len(rows["trajectories"]) or spread > REL or ratios[0] <= 1.0:
            rc |= fail(f"T5 adim alone: exit {code}, variables {zs[0]['names']}, St ratio {ratios[0]:.6g} spread {spread:.1e}")
        else:
            print(f"T5 adim alone, no stokes-length: no U V W T, no Nu; St on the cell's edge = {ratios[0]:.6g} x this "
                  f"run's on every row (spread {spread:.1e}) PASS")
    except (OSError, ValueError, IndexError, KeyError, ZeroDivisionError) as e:
        rc |= fail(f"T5 ref-cell: {e}")

    if rc:
        print("[FAIL] traj-variables violation(s) -- see above.")
    return rc


if __name__ == "__main__":
    sys.exit(main())

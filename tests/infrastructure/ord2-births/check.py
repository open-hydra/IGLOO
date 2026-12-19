#!/usr/bin/env python3
"""ord2-births: parcels born at gas order 2 far from the geometry cell their parent last tracked take a gas dual cell
that holds their point. In an interior dual cell a parcel's geometry cell is not followed, so a birth's search seeded
there finds no dual cell holding the point and takes the nearest candidate (the solver's warning '<n> gas dual-cell
search(es) that no dual cell of the block accepted'); seeded from the parent's dual cell it finds the one the face
rule gives.

  R  burn-box-residue's deck at gas order 2 (this directory's run): 25 aluminium parcels burn out about 30 cells past
     their injection cell and each leaves an oxide residue
  K  make_box_case's box, gas 200 m/s and 300 m/s beyond x = 0.075 m: five water drops at the gas speed shed no
     child before it, Reitz-KHRT children past it (input-k.ini, run in OUTPUT/leg-k)

Each leg: the run ends (exit 0), births exist (K: all more than two cells past the injection, the premise), and the
run prints no dual-cell search that no dual cell accepted.
Usage: check.py (IGLOO_EXE names the solver)"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
IGLOO = os.environ.get("IGLOO_EXE", os.path.abspath(os.path.join(HERE, "..", "..", "..", "bin", "IGLOO")))
MISS = re.compile(r"\[WARNING\] (\d+) gas dual-cell search\(es\) that no dual cell of the block accepted")
X_INJ, H = 0.0016, 0.0025          # the drops' injection x and the box's cell length along x (leg K)
fails = []


def misses(out):
    m = MISS.search(open(out).read())
    return int(m.group(1)) if m else 0


def births(traj):
    """{ID: (parent, first-row X)} of the trajectory zones whose parent is not 0"""
    out, cols, cur = {}, None, None
    for line in open(traj):
        s = line.strip()
        if not s:
            continue
        if s.lower().startswith("variables"):
            cols = re.findall(r'"([^"]*)"', s)
        elif s.lower().startswith("zone"):
            m = re.search(r"ID\s+(\d+)\s+parent\s+(\d+)", s)
            cur = (int(m.group(1)), int(m.group(2))) if m else None
        elif cur and cur[1] != 0 and cur[0] not in out:
            out[cur[0]] = (cur[1], float(dict(zip(cols, s.split()))["X"]))
    return out


# R: this directory's run
log = open(os.path.join(HERE, "run_out.txt")).read()
m = re.search(r"born parcels only \(residues and births: (\d+)\)", log)
n_res = int(m.group(1)) if m else 0
if n_res == 0:
    fails.append("R: no residue born: the leg is vacuous")
n = misses(os.path.join(HERE, "run_out.txt"))
if n:
    fails.append("R: %d gas dual-cell search(es) no dual cell accepted (%d residues)" % (n, n_res))
print("  R: %d residues, %d dual-cell search(es) no dual cell accepted" % (n_res, n))

# K: the two-speed box
deck = os.path.join(HERE, "OUTPUT", "deck-k")
leg = os.path.join(HERE, "OUTPUT", "leg-k")
os.makedirs(deck, exist_ok=True)
os.makedirs(os.path.join(leg, "OUTPUT"), exist_ok=True)
subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), deck, "--no-inlet",
                "--ug", "200", "--u2", "300"], check=True, stdout=subprocess.DEVNULL)
for f in ("phase.txt", "properties.dat"):
    if not os.path.lexists(os.path.join(deck, f)):
        os.symlink(os.path.join("..", "..", "..", "..", "breakup", "khrt-e2e", "INPUT", f), os.path.join(deck, f))
if not os.path.lexists(os.path.join(leg, "INPUT")):
    os.symlink(deck, os.path.join(leg, "INPUT"))
open(os.path.join(leg, "input.ini"), "w").write(open(os.path.join(HERE, "input-k.ini")).read())
with open(os.path.join(leg, "run_out.txt"), "w") as o, open(os.path.join(leg, "run_err.txt"), "w") as e:
    rc = subprocess.run([IGLOO], cwd=leg, stdout=o, stderr=e).returncode
if rc != 0:
    fails.append("K: the run exited %d" % rc)
else:
    kids = births(os.path.join(leg, "OUTPUT", "trajectories-A.dat"))
    near = [k for k, (p, x) in kids.items() if x <= X_INJ + 2 * H]
    if not kids:
        fails.append("K: no child shed: the leg is vacuous")
    if near:
        fails.append("K: %d child(ren) born within two cells of the injection: the premise fails" % len(near))
    n = misses(os.path.join(leg, "run_out.txt"))
    if n:
        fails.append("K: %d gas dual-cell search(es) no dual cell accepted (%d children)" % (n, len(kids)))
    print("  K: %d children, born at x %s m, %d dual-cell search(es) no dual cell accepted"
          % (len(kids), ", ".join(sorted({"%.4f" % x for p, x in kids.values()})), n))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] ord2-births: residues and breakup children born far from their parents' last geometry cell take a gas "
      "dual cell that holds them")

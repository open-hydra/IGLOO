#!/usr/bin/env python3
"""step-stage-gas: which gas a stage reads, on a frozen non-uniform gas (INPUT/, make_box_case.py --blocks 2
--periodic-y --no-inlet --nx 12 --ny 4 --nz 2 --ug 0 --u2 -2 --gradient 1e4 --wave-y 50 --wave-phase pi/2: u = 0 in
block 1 and -2 m/s in block 2, T linear in x and a sine in y). Stokes drag, Nu = 2 heat, 20 um parcels.
  R  gas order 1, `stepdrive run p dt 3` for (p, dt) = (2, 5e-4), (3, 1e-3): four parcels against a replica of the
     rows in which each stage takes the gas of the cell that holds its input state (step_tools.stage_gas_leg):
     position, velocity and T to 1e-12. Parcel 1 has stage states past the 101 face (block 2), parcel 2 past the
     201 face (the other side of the box), parcel 3 in the next cell of its block, parcel 4 stays in its cell; the
     replica with the gas of the step's start cell moves parcels 1-3 by more than 1e-6 (the check can see it).
  O  gas order 2 (OUTPUT/ord2: this input.ini with gas-order = 2), one parcel in block 1 at (0.03, 0.02, 0.02) moving
     along x at 1 m/s through T_g = c + G x (G = 1e4 K/m; c from the cells' values at y = 0.02): the error of T at
     t = 1e-3 s against the exact solution, `stepdrive run p dt N` for (dt, N) = (1e-4, 10), (5e-5, 20),
     (2.5e-5, 40): ratios in [1.95, 2.05], [3.8, 4.2], [7, 9] for p = 1, 2, 3

Usage: check.py <stepdrive>
"""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

D, N = 2.0e-5, 100.0
PARCELS = [((0.07462, 0.03, 0.02), (1.0, 0.0, 0.0)), ((0.03, 0.04962, 0.02), (0.0, 1.0, 0.0)),
           ((0.03712, 0.02, 0.02), (1.0, 0.0, 0.0)), ((0.0510, 0.02, 0.02), (0.2, 0.0, 0.0))]
T0 = 600.0
LEGS = ((2, 5.0e-4), (3, 1.0e-3))
NS = 3
G = 1.0e4
X5 = (0.03, 0.02, 0.02)
RUNS = ((1.0e-4, 10), (5.0e-5, 20), (2.5e-5, 40))
WIN = {1: (1.95, 2.05), 2: (3.8, 4.2), 3: (7.0, 9.0)}

fails = []
drv = os.path.abspath(sys.argv[1])
blocks = st.read_solfile("INPUT/solfile.tec")

# R: the replica at gas order 1
for p, dt in LEGS:
    tag = "r-p%d" % p
    rc, out, err, log = st.run(drv, ["run", p, dt, NS, "OUTPUT/%s.bin" % tag], tag, fails=fails)
    if rc != 0:
        continue
    par = sorted(st.parse_log(log)["PARCEL"], key=lambda r: r["ID"])
    if len(par) != len(PARCELS):
        fails.append("R p=%d: %d parcels logged, expected %d" % (p, len(par), len(PARCELS)))
        continue
    for r, (x0, v0) in zip(par, PARCELS):
        x, v, T = st.stage_gas_leg(blocks, p, dt, NS, x0, v0, T0, D, N)
        xf, vf, Tf = st.stage_gas_leg(blocks, p, dt, NS, x0, v0, T0, D, N, frozen=True)
        ex = max(abs(a - b) for a, b in zip(r["x"], x)) / 0.15
        ev = max(abs(a - b) for a, b in zip(r["v"], v)) / max(1.0, max(abs(q) for q in v))
        eT = st.rel(r["T"], T)
        seen = max(max(abs(a - b) for a, b in zip(vf, v)), abs(Tf - T) / T)
        print("  p=%d parcel %d: errors x %.1e, v %.1e, T %.1e (the start cell's gas moves it by %.1e)"
              % (p, r["ID"], ex, ev, eT, seen))
        if max(ex, ev, eT) > 1e-12:
            fails.append("R p=%d parcel %d: x %r, v %r, T %.16e; replica x %r, v %r, T %.16e"
                         % (p, r["ID"], r["x"], r["v"], r["T"], x, v, T))
        if r["ID"] <= 3 and seen < 1e-6:
            fails.append("R p=%d parcel %d: the start cell's gas changes it by %.1e only" % (p, r["ID"], seen))

# O: the order at gas order 2 against the exact solution
tau, tauT = st.tau(D), st.tau_T(D)
ib, i, j, k = st.box_cell(blocks, X5)
b = blocks[ib]
nx, ny = b["dims"][0] - 1, b["dims"][1] - 1
yc = [0.5 * (b["ys"][q] + b["ys"][q + 1]) for q in range(ny)]
j0 = j if X5[1] >= yc[j] else j - 1
w = (X5[1] - yc[j0]) / (yc[j0 + 1] - yc[j0])
xc = 0.5 * (b["xs"][i] + b["xs"][i + 1])
off = [b["T"][i + nx * (jj + ny * k)] - G * xc for jj in (j0, j0 + 1)]
c = (1.0 - w) * off[0] + w * off[1]
A, B = c + G * (X5[0] + tau), G * tau
K = -B / (1.0 - tauT / tau)
C = T0 - A - K
t1 = 1.0e-3
T_exact = A + K * math.exp(-t1 / tau) + C * math.exp(-t1 / tauT)
os.makedirs("OUTPUT/ord2/OUTPUT", exist_ok=True)
ini = open("input.ini").read()
assert ini.count("gas-order      = 1") == 1
open("OUTPUT/ord2/input.ini", "w").write(ini.replace("gas-order      = 1", "gas-order      = 2"))
open("OUTPUT/ord2/pop.txt", "w").write("material x y z u v w T d N\nA %r %r %r  1.0 0.0 0.0  %r %r %r\n"
                                       % (X5[0], X5[1], X5[2], T0, D, N))
if not os.path.lexists("OUTPUT/ord2/INPUT"):
    os.symlink(os.path.join("..", "..", "INPUT"), "OUTPUT/ord2/INPUT")
here = os.getcwd()
os.chdir("OUTPUT/ord2")
for p in (1, 2, 3):
    errs = []
    for dt, n in RUNS:
        tag = "o-p%d-%d" % (p, n)
        rc, out, err, log = st.run(drv, ["run", p, dt, n, "OUTPUT/%s.bin" % tag], tag, fails=fails)
        par = st.parse_log(log)["PARCEL"] if rc == 0 else []
        errs.append(par[0]["T"] - T_exact if par else float("nan"))
    ratios = [errs[q] / errs[q + 1] for q in range(2)]
    print("  O p=%d: T errors %s (exact %.10f), ratios %s" % (p, " ".join("%+.6e" % e for e in errs), T_exact,
                                                             " ".join("%.4f" % r for r in ratios)))
    lo, hi = WIN[p]
    if not all(lo <= r <= hi for r in ratios):
        fails.append("O p=%d: ratios %r outside [%g, %g]" % (p, ratios, lo, hi))
os.chdir(here)

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-stage-gas: each stage reads the gas where its state lies, past a 101 and a 201 face too")

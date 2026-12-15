#!/usr/bin/env python3
"""step-offer-ord2: the offer at gas order 2 against the spectral radius of the coupled slip and heat systems.

Parcels of 20 um (Stokes drag, Nu = 2 heat; ../step-books-ord2/input.ini with gas-order as the leg needs), u = 1 m/s,
T = 600 K, on frozen gases at rest at 600 K; `stepdrive offer p`, p = 1, 2, 3, in OUTPUT/<leg>/. tools/step_bound.py
builds the linear system with IGLOO's kernels, its spectral radius (numpy) and the rate bound in closed form; the
offer's bound is B = r1 / offer.
  L2  deck P2D (tools/make_box_case.py --ug 0 --no-inlet --nz 1: planar 2-D), nine parcels (N 1e5) around cell
      (10, 3), 0.55 cells off its centre: B = the closed form to 1e-12; spectral radius <= B (0.7408 B)
  L3  deck A (../step-deck-a), the same in 3-D, 27 parcels (0.5551 B); its offer at 1 and 4 threads equal
  LI  deck E1 (../step-events-e1: two blocks joined by 101 at x = 0.075), eight parcels (N 1e5) around the centre of
      the dual cell across the face, four in each block: B = the closed form; spectral radius = B to 1e-9
  LIR deck E1 with walls (301) on its y faces, eight parcels in the dual cell across the 101 face at the y = 0 wall:
      the class sum and the factor 2 of the wall together; B = the closed form; spectral radius <= B (0.7439 B)
  LI-s, LIR-s  LI and LIR with NoHeat: the slip system alone (1.0000 B, 0.7502 B); every other fixed leg is bound by
      the heat system
  LM  deck E1 with walls (301) on block 1's y faces, block 2 periodic in y: the vertex class at the 101 face's y = 0
      edge holds members of factor 2 (block 1) and 1 (block 2); four parcels in it (one in block 1), NoHeat: B =
      a + sum_j L_j M_j a / (8 rho V), each parcel's load with its own member's factor, the class shared by eight
      equal cells (closed form only)
  LR  deck A, one parcel (N 1e5) in a dual cell with ghost nodes, at an x face and at a corner: B = the closed form
      with the ring factor 2 per such axis; spectral radius <= B (0.7732 B, 0.3689 B)
  LO  L2's and L3's parcels at gas order 1: B = the closed form of the parcels' own cells to 1e-12
  LS  twelve random populations (seeds 1-12; A for odd, P2D for even; positions anywhere in the deck): B = the
      closed form, spectral radius <= B
  LC  the dual cell the offer keeps for the first stage of the step: deck E1 at gas order 2, nine parcels at 5 m/s,
      3 stages, dt 1e-3; `reoffer` offers again inside step 1 (after its first stage) and gives step 2 against that
      offer: both steps' logs equal those of `run 3 1e-3 2` (the STEP lines without their offer), one thread
Usage: check.py <stepdrive>"""
import os
import random
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import step_tools as st
import step_bound as sb

D, NP = 2.0e-5, 1.0e5
fails = []
worst = [0.0]
drv = os.path.abspath(sys.argv[1])
ini0 = open(os.path.join(HERE, "..", "step-books-ord2", "input.ini")).read()
assert ini0.count("gas-order      = 2") == 1 and ini0.count("heat-transfer = Stokes") == 1

# deck P2D, generated
a2 = os.path.join(HERE, "OUTPUT", "deck-a2")
os.makedirs(a2, exist_ok=True)
subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), a2, "--ug", "0",
                "--no-inlet", "--nz", "1"], check=True, stdout=subprocess.DEVNULL)
for f in ("phase.txt", "properties.dat"):
    os.symlink(os.path.join("..", "..", "..", "..", "common", f), os.path.join(a2, f))
# deck E1 with walls on its y faces: each 201 record becomes 301, its partner line dropped
e1 = os.path.join(HERE, "..", "step-events-e1", "INPUT")
e1w = os.path.join(HERE, "OUTPUT", "deck-e1w")
os.makedirs(e1w, exist_ok=True)
bc, skip = [], False
for ln in open(os.path.join(e1, "bc.txt")).read().splitlines():
    if skip:
        skip = False
        continue
    if len(ln.split()) == 6 and ln.split()[5] == "201":
        bc.append(ln[:ln.rindex("201")] + "301")
        skip = True
    else:
        bc.append(ln)
assert sum(1 for ln in bc if ln.endswith(" 301")) == 600 and not any(ln.endswith(" 201") for ln in bc)
open(os.path.join(e1w, "bc.txt"), "w").write("\n".join(bc) + "\n")
for f in ("solfile.tec", "phase.txt", "properties.dat"):
    os.symlink(os.path.abspath(os.path.join(e1, f)), os.path.join(e1w, f))
# deck E1 with walls on block 1's y faces only: block 2 keeps its periodic y faces
e1m = os.path.join(HERE, "OUTPUT", "deck-e1m")
os.makedirs(e1m, exist_ok=True)
bc, skip = [], False
for ln in open(os.path.join(e1, "bc.txt")).read().splitlines():
    if skip:
        skip = False
        continue
    if len(ln.split()) == 6 and ln.split()[0] == "1" and ln.split()[5] == "201":
        bc.append(ln[:ln.rindex("201")] + "301")
        skip = True
    else:
        bc.append(ln)
assert sum(1 for ln in bc if ln.endswith(" 301")) == 300 and sum(1 for ln in bc if ln.endswith(" 201")) == 300
open(os.path.join(e1m, "bc.txt"), "w").write("\n".join(bc) + "\n")
for f in ("solfile.tec", "phase.txt", "properties.dat"):
    os.symlink(os.path.abspath(os.path.join(e1, f)), os.path.join(e1m, f))
DECKS = {"A": os.path.join(HERE, "..", "step-deck-a", "INPUT"), "P2D": a2, "E1": e1, "E1W": e1w, "E1M": e1m}
BLK = {k: st.read_solfile(os.path.join(v, "solfile.tec")) for k, v in DECKS.items()}
BOX = {k: sb.box_of(v) for k, v in BLK.items()}
GAS = {k: sb.gas_of(v) for k, v in BLK.items()}


def leg(tag, deck, pos, n, order=2, threads=None, ps=(1, 2, 3), heat=True):
    """the offers of the parcels at pos (n each) on deck, gas order `order` (heat False: NoHeat): {p: offer}"""
    d = os.path.join(HERE, "OUTPUT", tag)
    os.makedirs(os.path.join(d, "OUTPUT"), exist_ok=True)
    ini = ini0.replace("gas-order      = 2", "gas-order      = %d" % order)
    if not heat:
        ini = ini.replace("heat-transfer = Stokes", "heat-transfer = NoHeat")
    open(os.path.join(d, "input.ini"), "w").write(ini)
    open(os.path.join(d, "pop.txt"), "w").write("material x y z u v w T d N\n" + "".join(
        "A %r %r %r  1.0 0.0 0.0  600.0 %r %r\n" % (x[0], x[1], x[2], D, n) for x in pos))
    if not os.path.lexists(os.path.join(d, "INPUT")):
        os.symlink(os.path.abspath(DECKS[deck]), os.path.join(d, "INPUT"))
    here = os.getcwd()
    os.chdir(d)
    out = {}
    for p in ps:
        rc, o, e, log = st.run(drv, ["offer", p], "offer-p%d%s" % (p, "" if threads is None else "-t%d" % threads),
                               threads=threads, fails=fails)
        if rc == 0:
            out[p] = (st.parse_log(log)["OFFERED"][0], [l for l in log if l.startswith("OFFERED")][0])
    os.chdir(here)
    return out


def judge(tag, deck, pos, n, order=2, want="le", ratio=None, heat=True):
    box, gas = BOX[deck], GAS[deck]
    pp = [sb.parcel(box, x, D, n, gas) for x in pos]
    if not heat:
        for q in pp:
            q["b"] = 0.0
    B = sb.bound(box, pp, gas, order)
    true = sb.true_rate(box, pp, gas) if order == 2 else None
    offers = leg(tag, deck, pos, n, order, heat=heat)
    for p, (off, _) in offers.items():
        Bi = sb.r1(p) / off
        worst[0] = max(worst[0], st.rel(Bi, B))
        if st.rel(Bi, B) > 1e-12:
            fails.append("%s p=%d: r1/offer %.16e, the closed form %.16e (rel %.2e)" % (tag, p, Bi, B, st.rel(Bi, B)))
        if true is not None and true > Bi * (1.0 + 1e-9):
            fails.append("%s p=%d: the spectral radius %.10e exceeds r1/offer %.10e (ratio %.4f)" % (tag, p, true, Bi,
                                                                                               true / Bi))
    if true is not None:
        print("  %s: closed form %.10e, spectral radius %.10e (ratio %.4f)" % (tag, B, true, true / B))
        if ratio is not None and abs(true / B - ratio) > 1e-3:
            fails.append("%s: spectral radius / bound %.6f, expected %.4f" % (tag, true / B, ratio))
    else:
        print("  %s: closed form %.10e" % (tag, B))
    return offers


L2 = sb.lattice(0.02375, 0.025, 0.025, 0.0025, 0.01, 0.0, 2)
L3 = sb.lattice(0.02375, 0.025, 0.025, 0.0025, 0.01, 0.01, 3)
LI = [(x, y, z) for x in (0.0749, 0.0751) for y in (0.0298, 0.0302) for z in (0.0298, 0.0302)]
LIR = [(x, y, z) for x in (0.0749, 0.0751) for y in (0.0002, 0.0004) for z in (0.0253, 0.0257)]
judge("L2", "P2D", L2, NP, ratio=0.7408)
o3 = judge("L3", "A", L3, NP, ratio=0.5551)
judge("LI", "E1", LI, NP, ratio=1.0)
judge("LIR", "E1W", LIR, NP, ratio=0.7439)
judge("LI-s", "E1", LI, NP, ratio=1.0, heat=False)
judge("LIR-s", "E1W", LIR, NP, ratio=0.7502, heat=False)
# LM: a class of members with factors 2 (block 1) and 1 (block 2); each parcel's load takes its own member's factor
LM = [(0.0748, 0.0003, 0.0255), (0.0752, 0.0003, 0.0255), (0.0753, 0.0004, 0.0262), (0.0754, 0.0002, 0.0258)]
xs, ys, zs = BLK["E1"][0]["xs"], BLK["E1"][0]["ys"], BLK["E1"][0]["zs"]
VE1 = (xs[1] - xs[0]) * (ys[1] - ys[0]) * (zs[1] - zs[0])
pm = [sb.parcel(BOX["E1"], x, D, NP, GAS["E1"]) for x in LM]
BM = pm[0]["a"] + sum((2.0 if x[0] < 0.075 else 1.0) * q["M"] * q["a"] for x, q in zip(LM, pm)) / (
    8.0 * GAS["E1"]["rho"] * VE1)
for p, (off, _) in leg("LM", "E1M", LM, NP, heat=False).items():
    Bi = sb.r1(p) / off
    worst[0] = max(worst[0], st.rel(Bi, BM))
    if st.rel(Bi, BM) > 1e-12:
        fails.append("LM p=%d: r1/offer %.16e, the closed form %.16e (rel %.2e)" % (p, Bi, BM, st.rel(Bi, BM)))
print("  LM: closed form %.10e" % BM)
judge("LR-face", "A", [(0.0002, 0.0255, 0.0255)], NP, ratio=0.7732)
judge("LR-corner", "A", [(0.0002, 0.0008, 0.0008)], NP, ratio=0.3689)
judge("LO-2", "P2D", L2, NP, order=1)
judge("LO-3", "A", L3, NP, order=1)
# thread-count invariance: L3's offer line at 1 and 4 threads
t1 = leg("L3-t1", "A", L3, NP, threads=1, ps=(3,))
t4 = leg("L3-t4", "A", L3, NP, threads=4, ps=(3,))
if 3 in t1 and 3 in t4 and t1[3][1] != t4[3][1]:
    fails.append("L3: the offer at 1 thread %r, at 4 threads %r" % (t1[3][1], t4[3][1]))
# random populations
for seed in range(1, 13):
    deck = "A" if seed % 2 else "P2D"
    box = BOX[deck]
    g = random.Random(seed)
    J = g.randint(1, 10)
    zlo, zhi = (1e-6, 0.05 - 1e-6) if box.dims == 3 else (0.025, 0.025)
    pos = [(round(g.uniform(1e-6, 0.15 - 1e-6), 7), round(g.uniform(1e-6, 0.05 - 1e-6), 7),
            round(g.uniform(zlo, zhi), 7)) for _ in range(J)]
    n = round(10 ** g.uniform(2, 5.5), 3)
    judge("LS-%02d" % seed, deck, pos, n, want="le")

# the cached dual cell: an offer inside a step keeps none; a step given without an offer of its own searches
d = os.path.join(HERE, "OUTPUT", "LC")
os.makedirs(os.path.join(d, "OUTPUT"), exist_ok=True)
open(os.path.join(d, "input.ini"), "w").write(ini0)
open(os.path.join(d, "pop.txt"), "w").write("material x y z u v w T d N\n" + "".join(
    "A %r 0.0255 0.0255  5.0 0.0 0.0  600.0 %r 10.0\n" % (round(0.0201 + 3.0e-4 * i, 7), D) for i in range(9)))
if not os.path.lexists(os.path.join(d, "INPUT")):
    os.symlink(os.path.abspath(e1), os.path.join(d, "INPUT"))
here = os.getcwd()
os.chdir(d)
logs = {}
for mode in ("run", "reoffer"):
    rc, o, e, log = st.run(drv, [mode, 3, 1.0e-3, 2, "OUTPUT/%s.bin" % mode], "LC-" + mode, threads=1, fails=fails)
    logs[mode] = [" ".join(l.split()[:3] + l.split()[4:]) if l.startswith("STEP ") else l for l in log]
os.chdir(here)
if logs["run"] != logs["reoffer"] or not any(l.startswith("SRC ") for l in logs["run"]):
    diff = [i for i, (a, b) in enumerate(zip(logs["run"], logs["reoffer"])) if a != b]
    fails.append("LC: the steps with an offer inside step 1 differ from run's: %d lines (%d, %d), first %r"
                 % (len(diff), len(logs["run"]), len(logs["reoffer"]), diff[:3]))
else:
    print("  LC: %d log lines equal (two steps, one with an offer inside it)" % len(logs["run"]))
print("  r1/offer against the closed form: largest relative difference %.2e" % worst[0])

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-offer-ord2: the gas-order-2 offer bounds the coupled system, its closed form to 1e-12")

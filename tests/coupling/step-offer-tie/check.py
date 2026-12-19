#!/usr/bin/env python3
"""step-offer-tie: the gas-order-2 offer of parcels ON dual nodes (cell centres), each in the dual cell the face rule
gives it (src/lib/obj_particles.f90 ruleDualCell through findDualCell): the cells the velocity points into, then,
where it has no component across a face, those the gas velocity points into, then the closer centre, then the lowest
index. The gas of both decks is at rest and both are uniform, so the centres around a node are equally far and the
rule reduces to: along each axis the side the velocity points to, the lower one when it has no component along that
axis.

Parcels of 20 um (Stokes drag, Nu = 2 heat; ../step-books-ord2/input.ini), parcel q carrying N = 1e5 (1 + q/10), on the
frozen gases at rest of deck P2D (tools/make_box_case.py --ug 0 --no-inlet --nz 1: planar 2-D, 60 x 5 cells) and deck A
(../step-deck-a: 60 x 5 x 5); `stepdrive offer p`, p = 1, 2, 3, in OUTPUT/<leg>/. The closed form is
tools/step_bound.py's bound (the slip and heat bounds of the cells the dual cells load) with each parcel's dual cell
chosen by the rule (tie_kernels below); its spectral-radius check is step-offer-ord2's business.
  IN    the neighbours of cell G = (10, 3) (P2D: 8) or (10, 3, 3) (A: 26) at their centres, each moving toward G
  XO    the same, moving along x only (toward G's column)
  ZERO  the same at rest
  RY0   one parcel at the centre of cell (10, 1[, 3]), at rest: the ring dual cell below it
  RX+   one parcel at the centre of cell (1, 3[, 3]) moving +x: the interior dual cell; RX- moving -x: the ring one
  RY0-RING  RY0 with every value of the gas ghost ring set to 1e6 after setup (`stepdrive offer p 1e6`): the offer
        fills the ring from the interior before the face rule reads the gas there, so the closed form is RY0's
Each leg at the nodes and with every coordinate that lies on a node moved by -4 and +4 ulp:
  T1  r1/offer = the closed form to 1e-12, at every displacement
  T2  the OFFERED line the same at -4, 0 and +4 ulp (the dual cell follows the velocity, not the last bits)
Usage: check.py <stepdrive>"""
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import step_tools as st  # noqa: E402
import step_bound as sb  # noqa: E402

D, NP = 2.0e-5, 1.0e5
BAND = 1e-9    # a coordinate within 1e-9 of a cell width of a centre is on that node (the legs: 0 or 4 ulp off it)
fails = []
worst = [0.0]
drv = os.path.abspath(sys.argv[1])
ini0 = open(os.path.join(HERE, "..", "step-books-ord2", "input.ini")).read()
assert ini0.count("gas-order      = 2") == 1 and ini0.count("heat-transfer = Stokes") == 1

p2d = os.path.join(HERE, "OUTPUT", "deck-p2d")
os.makedirs(p2d, exist_ok=True)
subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), p2d, "--ug", "0",
                "--no-inlet", "--nz", "1"], check=True, stdout=subprocess.DEVNULL)
for f in ("phase.txt", "properties.dat"):
    if not os.path.lexists(os.path.join(p2d, f)):
        os.symlink(os.path.join("..", "..", "..", "..", "common", f), os.path.join(p2d, f))
DECKS = {"P2D": p2d, "A": os.path.join(HERE, "..", "step-deck-a", "INPUT")}
BLK = {k: st.read_solfile(os.path.join(v, "solfile.tec")) for k, v in DECKS.items()}
BOX = {k: sb.box_of(v) for k, v in BLK.items()}
GAS = {k: sb.gas_of(v) for k, v in BLK.items()}


def node_of(box, ax, x):
    """the index in box.cg[ax] of the centre x lies on (within BAND of a cell width), else None"""
    k = int(np.argmin(np.abs(box.cg[ax] - x)))
    h = box.h[ax][min(max(k - 1, 0), box.n[ax] - 1)]
    return k if abs(box.cg[ax][k] - x) <= BAND * h else None


def tie_kernels(box, x, v):
    """step_bound.Box.kernels with the face rule: on a node, the dual cell on the side v points to (lower at 0)"""
    geo, dual, Ws, Ds = [], [], [], []
    for ax in range(3):
        if ax < box.dims:
            N, cg, h = box.n[ax], box.cg[ax], box.h[ax]
            k = node_of(box, ax, x[ax])
            if k is None:
                g = min(max(int(np.searchsorted(cg[1:N + 1], x[ax], side='right')), 0), N)
            else:   # node k is the upper corner of dual cell k and the lower of k + 1 (1-based dual index g + 1)
                g = min(max(k if v[ax] > 0 else k - 1, 0), N)
            t = (x[ax] - cg[g]) / (cg[g + 1] - cg[g])
            W = np.zeros(N)
            for node, w in ((g, 1 - t), (g + 1, t)):
                if 1 <= node <= N:
                    W[node - 1] += w
                else:
                    q = 0 if node == 0 else N - 1
                    W[q] += 2 * w
                    W[q + (1 if node == 0 else -1)] -= w
            cells = [c for c in (g - 1, g) if 0 <= c < N]
            Dv = np.zeros(N)
            for c in cells:
                Dv[c] = h[c] / sum(h[e] for e in cells)
            g += 1
        else:
            g, W, Dv = 1, np.ones(1), np.ones(1)
        gc = min(max(int(np.searchsorted(box.nodes[ax], x[ax], side='right')) - 1, 0), box.n[ax] - 1)
        geo.append(gc); dual.append(g); Ws.append(W); Ds.append(Dv)
    flat = geo[0] + box.n[0] * (geo[1] + box.n[1] * geo[2])
    return flat, tuple(dual), np.einsum('i,j,k->kji', *Ws).ravel(), np.einsum('i,j,k->kji', *Ds).ravel()


def closed_form(deck, pop):
    box, gas = BOX[deck], GAS[deck]
    ps = []
    for q, (x, v) in enumerate(pop):
        p = sb.parcel(box, x, D, NP * (1.0 + 0.1 * q), gas)
        p['k'] = tie_kernels(box, x, v)
        ps.append(p)
    return sb.bound(box, ps, gas, 2)


def shifted(box, x, k):
    """x with every coordinate that lies on a node moved by k ulp"""
    out = list(x)
    for ax in range(box.dims):
        if node_of(box, ax, x[ax]) is not None:
            for _ in range(abs(k)):
                out[ax] = float(np.nextafter(out[ax], np.inf if k > 0 else -np.inf))
    return tuple(out)


def run_leg(tag, deck, pop, ps=(1, 2, 3), ring=None):
    """{p: (offer, OFFERED line)} of stepdrive offer p [ring] on the population [(x, v), ...]"""
    d = os.path.join(HERE, "OUTPUT", tag)
    os.makedirs(os.path.join(d, "OUTPUT"), exist_ok=True)
    open(os.path.join(d, "input.ini"), "w").write(ini0)
    open(os.path.join(d, "pop.txt"), "w").write("material x y z u v w T d N\n" + "".join(
        "A %r %r %r  %r %r %r  600.0 %r %r\n" % (x[0], x[1], x[2], float(v[0]), float(v[1]), float(v[2]), D,
                                                 NP * (1.0 + 0.1 * q)) for q, (x, v) in enumerate(pop)))
    if not os.path.lexists(os.path.join(d, "INPUT")):
        os.symlink(os.path.abspath(DECKS[deck]), os.path.join(d, "INPUT"))
    here = os.getcwd()
    os.chdir(d)
    out = {}
    for p in ps:
        rc, o, e, log = st.run(drv, ["offer", p] + ([] if ring is None else [ring]), "offer-p%d" % p, threads=1,
                               fails=fails)
        if ring is not None and not any(ln.split()[:1] == ["RING"] and float(ln.split()[1]) == ring for ln in log):
            fails.append("%s p=%d: the driver did not set the ghost ring" % (tag, p))
        if rc == 0:
            line = [ln for ln in log if ln.startswith("OFFERED")]
            if line:
                out[p] = (st.parse_log(log)["OFFERED"][0], line[0])
            else:
                fails.append("%s p=%d: no OFFERED line" % (tag, p))
    os.chdir(here)
    return out


def legs(deck):
    box = BOX[deck]
    dims = box.dims
    G = (9, 2, 2) if dims == 3 else (9, 2, 0)

    def cen(i, j, k):
        return (float(box.c[0][i]), float(box.c[1][j]), float(box.c[2][k if dims == 3 else 0]))
    rng = [(-1, 0, 1)] * dims + [(0,)] * (3 - dims)
    nb = [(di, dj, dk) for dk in rng[2] for dj in rng[1] for di in rng[0] if (di, dj, dk) != (0, 0, 0)]
    nodes = [cen(G[0] + di, G[1] + dj, G[2] + dk) for di, dj, dk in nb]
    toward = [(-di, -dj, -dk) for di, dj, dk in nb]
    return {
        "IN": list(zip(nodes, toward)),
        "XO": [(x, (v[0], 0, 0)) for x, v in zip(nodes, toward)],
        "ZERO": [(x, (0, 0, 0)) for x in nodes],
        "RY0": [(cen(9, 0, 2), (0, 0, 0))],
        "RX+": [(cen(0, 2, 2), (1, 0, 0))],
        "RX-": [(cen(0, 2, 2), (-1, 0, 0))],
    }


RING = 1.0e6
for deck in ("P2D", "A"):
    box = BOX[deck]
    named = legs(deck)
    named["RY0-RING"] = named["RY0"]
    for name, pop in named.items():
        B = closed_form(deck, pop)
        lines = {}
        for k in (0, -4, 4):
            popk = [(shifted(box, x, k), v) for x, v in pop]
            tag = "%s-%s%s" % (deck, name, "" if k == 0 else "%+dulp" % k)
            for p, (off, line) in run_leg(tag, deck, popk, ring=RING if name == "RY0-RING" else None).items():
                Bi = sb.r1(p) / off
                worst[0] = max(worst[0], st.rel(Bi, B))
                if st.rel(Bi, B) > 1e-12:
                    fails.append("T1 %s p=%d: r1/offer %.16e, the closed form %.16e (rel %.2e)" % (tag, p, Bi, B,
                                                                                                  st.rel(Bi, B)))
                lines.setdefault(p, set()).add(line)
        for p, s in sorted(lines.items()):
            if len(s) != 1:
                fails.append("T2 %s-%s p=%d: %d different OFFERED lines at -4, 0, +4 ulp" % (deck, name, p, len(s)))
        print("  %s-%s: closed form %.10e" % (deck, name, B))
print("  r1/offer against the closed form: largest relative difference %.2e" % worst[0])

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-offer-tie: parcels on dual nodes take the dual cell of their velocity, the offer its closed form "
      "to 1e-12 and the same bytes 4 ulp either side of the node, with the gas ghost ring set or not")

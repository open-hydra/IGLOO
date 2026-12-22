#!/usr/bin/env python3
"""step-inj-offer: a release enters the step offer of the step that makes it; an offer made inside a step makes none.

Deck J (tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1), Stokes drag at zero slip (kV = 1), NoHeat,
N = 3, 3 stages, step-tolerance 1e-3, dt = 3.75e-5, 60 steps (releases at steps 26 and 51, step-inj-train A).
  K1 gas order 1: offers of steps 1-25 huge; of steps 26 and 27 r1 tau_p / (1 + phi), of step 51 r1 tau_p /
     (1 + 2 phi), to 1e-12: r1 = (4! 1e-3)^(1/4), tau_p = 2950 d^2 / (18 mu), phi = M / (rho_g V_cell), M = the
     release mass (25 dt rate)
  K2 gas order 2: steps 1-25 huge, step 26 finite (its value depends on the dual cell of a point on a dual-node line,
     a tie: no closed form here)
  K3 `stepdrive reoffer 3 1e-3 4`, NoDrag: the release due at step 2 (clock 1e-3 >= the cadence) is not made: step 2
     was given against an offer computed inside step 1 (after its first stage), which holds no release; it comes at
     step 3, the next offer between steps, with the mass of two steps (clock 2e-3, M = 2e-3 rate, 1e-12)
  K4 `stepdrive reoffer2 3 1e-3 4`, NoDrag: K3's step 2, then a next_step inside step 2 between Shared_Step_Begin and
     its first stage, against which step 3 is given: that offer holds no release (a step is begun), so the release
     due since step 2 comes at step 4, the next offer between steps: one row per site, clock 3e-3, M = 3e-3 rate
  K3, K4: no mass is lost: at every step released + pending = 4 rate (sum of dt) and the parcels' mass = released
     (1e-12)
  K5 gas order 2 on deck D: deck J with [IGLOO-BC] ds = 1.0 (cm) (the steady pinning's hexagonal lattice anchored at
     cell (1, 1)'s centre) and the cells (m, 1) at a quarter of kV, so that only the sites of the cells (1, 2) and
     (2, 2) release in the run, each at its first point, off the dual-cell faces (the check refuses a point within
     1e-6 m of one): x = 1e-8 puts it in the dual layer gi = 1, its y and z against the cell centre give gj, gk.
     The offers of steps 26 and 27 (the two candidates, then the two parcels at x = 1e-8 + 10 dt, the same dual
     cells) against the closed form of next_step's dual sums: per dual cell the largest 1/tau_p and the
     sum of M/tau_p times 2 per axis on the ghost ring; per cell the largest of its eight dual cells plus the sum over
     its octants of V/8 over the dual cell's in-domain volume times that sum, over rho_g V; offer = r1 over the
     largest cell rate, to 1e-12
  K6 deck D at kV = 0.5 (slip 5 m/s), gas order 2, one stage, dt = 2e-5, run to the first release step: the gas
     source of that step (SRC lines) is the two parcels' stage-1 drag, -M (u_g - v)/tau_p each along x, spread over
     the geometry cells of each parcel's dual cell by V/8 over its in-domain volume: per cell to 1e-12 of the total,
     the total to 1e-10
Usage: check.py <stepdrive>"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import inj_tools as it  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
deck = it.make_deck(os.path.join(OUT, "deck-j"), ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1])
RATE = it.rate_401(2, 2)
DT = 0.0375 / 10.0 / 4 / 25
R1 = (math.factorial(4) * 1e-3) ** 0.25
TAU = it.RHO_P * it.D_P ** 2 / (18.0 * it.MU_G)
M = 25 * DT * RATE
PHI = M / (it.RHO_G * 0.0375 * 0.025 * 0.025)
WANT = {26: R1 * TAU / (1 + PHI), 27: R1 * TAU / (1 + PHI), 51: R1 * TAU / (1 + 2 * PHI)}
for tag, order in (("k1", 1), ("k2", 2)):
    dd = it.write_case(os.path.join(OUT, tag), deck, "offer " + tag, drag="Stokes", order=order)
    rc, out, err, log = it.leg(drv, dd, ["run", 3, repr(DT), 60, "OUTPUT/end.bin"], tag, threads=1, fails=fails)
    if rc != 0:
        continue
    off = {s: v[1] for s, v in it.parse(log)["STEP"].items()}
    if any(off.get(s, 0.0) < 1e300 for s in range(1, 26)):
        fails.append("K%s: an offer below huge in steps 1-25: %r" % (order, [off.get(s) for s in range(1, 26)][:4]))
    if not (0.0 < off.get(26, float("inf")) < 1e300):
        fails.append("K%s: the offer of step 26 %r is not finite" % (order, off.get(26)))
    if order == 1:
        for s, w in WANT.items():
            print("  k1 step %d: offer %.16e, expected %.16e (rel %.2e)" % (s, off.get(s, float("nan")), w,
                                                                           it.rel(off.get(s, 0.0), w)))
            if it.rel(off.get(s, 0.0), w) > 1e-12:
                fails.append("K1 step %d: offer %r, expected %.16e" % (s, off.get(s), w))
    else:
        print("  k2 step 26: offer %.16e" % off.get(26, float("nan")))
for tag, mode, t1, nrow in (("k3", "reoffer", 2e-3, 8), ("k4", "reoffer2", 3e-3, 4)):
    dd = it.write_case(os.path.join(OUT, tag), deck, "offer inside a step, " + mode)
    rc, out, err, log = it.leg(drv, dd, [mode, 3, 1e-3, 4, "OUTPUT/end.bin"], tag, threads=1, fails=fails)
    if rc != 0:
        continue
    r = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
    first = r[:4]
    if (len(r) != nrow or any(it.rel(x["time"], t1) > 1e-12 or it.rel(x["M"], t1 * RATE) > 1e-12 for x in first)):
        fails.append("%s: %d release rows %r, expected %d, the first four at %.0e s with M %.16e" %
                     (tag.upper(), len(r), [(x["time"], x["M"]) for x in first], nrow, t1, t1 * RATE))
    else:
        print("  %s: %d release rows, the first four at %.6e s, M %.12e kg" % (tag, len(r), first[0]["time"],
                                                                             first[0]["M"]))
    d = it.parse(log)
    for s in range(1, 5):
        inj, stp = d["INJ"].get(s), d["STEP"].get(s)
        if (inj is None or stp is None or it.rel(inj[0] + inj[5], 4 * RATE * 1e-3 * s) > 1e-12 or
                abs(stp[2] - inj[0]) > 1e-12 * max(inj[0], 1e-300)):
            fails.append("%s step %d: INJ %r, STEP %r: released + pending is not 4 rate s dt, or the parcels' mass "
                         "is not the released mass" % (tag.upper(), s, inj, stp))
            break



def dual_of(c, h, n):
    """The dual index (1-based) along one axis of coordinate c in a row of n cells of size h: the cell's own index
    below its centre, the next above it; None within 1e-6 m of a centre (a tie the face rule decides)."""
    m = min(int(c // h) + 1, n)
    off = c - (m - 0.5) * h
    if abs(off) < 1e-6:
        return None
    return m if off < 0.0 else m + 1


def dual_model(parcels, nx, ny, nz, tau, rho):
    """next_step's cell rates at gas order 2 on the uniform box from parcels [(x, y, z, M)] at zero slip: per dual
    cell the largest 1/tau and the ring-scaled sum of M/tau; per geometry cell (i, j, k) the largest of its eight
    dual cells plus the in-domain-volume weighted sum over rho V. Returns {cell: rate}, {dual: weight row}."""
    dx, dy, dz = it.LX / nx, it.LY / ny, it.LZ / nz
    V = dx * dy * dz
    mx, sm = {}, {}
    for x, y, z, M in parcels:
        D = (dual_of(x, dx, nx), dual_of(y, dy, ny), dual_of(z, dz, nz))
        if None in D:
            return None
        ring = 2 ** sum(1 for g, n in zip(D, (nx, ny, nz)) if g in (1, n + 1))
        mx[D] = max(mx.get(D, 0.0), 1.0 / tau)
        sm[D] = sm.get(D, 0.0) + ring * M / tau

    def cells(D):
        return [(i, j, k) for i in (D[0] - 1, D[0]) for j in (D[1] - 1, D[1]) for k in (D[2] - 1, D[2])
                if 1 <= i <= nx and 1 <= j <= ny and 1 <= k <= nz]
    rate = {}
    for i in range(1, nx + 1):
        for j in range(1, ny + 1):
            for k in range(1, nz + 1):
                octs = [(i + a, j + b, k + c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
                q = max(mx.get(D, 0.0) for D in octs)
                q += sum(sm.get(D, 0.0) / len(cells(D)) for D in octs) / (rho * V)
                rate[(i, j, k)] = q
    return rate, {D: cells(D) for D in sm}


DEDGE = ["--nx", 4, "--ny", 2, "--nz", 2, "--kt", 1]


def slow_row(m, n, payload):
    """rewrite_inlets' fn of deck D: the cells (m, 1) at a quarter of the deck's kV (field 2), so that they release
    after the run: their first points (the ds lattice's anchor row, z = 0.0125) lie on dual-cell faces."""
    w = payload.split()
    if n == 1:
        w[1] = "%.10E" % (0.25 * float(w[1]))
    return 401, " ".join(w)


for tag, kv in (("k5", 1.0), ("k6", 0.5)):
    deckD = it.make_deck(os.path.join(OUT, "deck-" + tag), DEDGE + ["--kv", kv])
    it.rewrite_inlets(deckD, slow_row)
    dd = it.write_case(os.path.join(OUT, tag), deckD, "offer " + tag + ", gas order 2", drag="Stokes", order=2,
                       bc="parcels-per-cell = 3\nds = 1.0")
    if tag == "k5":
        dt, ns = DT, 3
        args = ["run", ns, repr(dt), 27, "OUTPUT/end.bin"]
    else:
        dt, ns = 2e-5, 1
        first = it.release_train(4, [(1, 2), (2, 2)], 3, [dt] * 400, 1.0, v=10.0 * kv)[0][0]["step"]
        args = ["run", ns, repr(dt), first, "OUTPUT/end.bin"]
    rc, out, err, log = it.leg(drv, dd, args, tag, threads=1, fails=fails)
    if rc != 0:
        continue
    d = it.parse(log)
    rel = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
    keys = {(st_["m"], st_["g"], st_["s"]): st_["key"] for st_ in d["SITE"]}
    fast = [k for k, key in sorted(keys.items()) if key[3] == 2]
    pts = [d["POINT"].get(k) for k in fast]
    if len(keys) != 4 or len(fast) != 2 or None in pts or len(rel) != 2:
        fails.append("%s: %d sites (%d of the cells (m, 2)), %d release rows (expected 4, 2, 2)" %
                     (tag.upper(), len(keys), len(fast), len(rel)))
        continue
    if [[r["X"], r["Y"], r["Z"]] for r in rel] != [p[0] for p in pts]:
        fails.append("%s: the releases %r are not at the first points of the cells (m, 2)" %
                     (tag.upper(), [[r["X"], r["Y"], r["Z"]] for r in rel]))
        continue
    M = rel[0]["M"]
    if tag == "k5":
        for step, x in ((26, it.EPS_PIN), (27, it.EPS_PIN + 10.0 * DT)):
            model = dual_model([(x, p[0][1], p[0][2], r["M"]) for p, r in zip(pts, rel)], 4, 2, 2, TAU, it.RHO_G)
            if model is None:
                fails.append("K5: a first point within 1e-6 m of a dual-cell face: %r" % [p[0] for p in pts])
                break
            rate, owners = model
            want = R1 / max(rate.values())
            got = d["STEP"].get(step, [0.0, 0.0])[1]
            print("  k5 step %d: offer %.16e, closed form %.16e (rel %.2e); points %s, dual cells %s" %
                  (step, got, want, it.rel(got, want), [p[0][1:] for p in pts], sorted(owners)))
            if it.rel(got, want) > 1e-12:
                fails.append("K5 step %d: offer %r, expected %.16e (dual cells %s)" % (step, got, want, sorted(owners)))
    else:
        src = {tuple(int(v) for v in w[1:5]): [float(v) for v in w[5:9]] for w in (ln.split() for ln in log)
               if len(w) == 9 and w[0] == "SRC"}
        share = {}
        for p in pts:
            D = (dual_of(it.EPS_PIN, it.LX / 4, 4), dual_of(p[0][1], it.LY / 2, 2), dual_of(p[0][2], it.LZ / 2, 2))
            if None in D:
                fails.append("K6: a first point within 1e-6 m of a dual-cell face: %r" % p[0])
                break
            cs = [(1, i, j, k) for i in (D[0] - 1, D[0]) for j in (D[1] - 1, D[1]) for k in (D[2] - 1, D[2])
                  if 1 <= i <= 4 and 1 <= j <= 2 and 1 <= k <= 2]
            for c in cs:
                share[c] = share.get(c, 0.0) + 0.5 / len(cs)
        tot = sum(v[0] for v in src.values())
        want_tot = -2.0 * M * (it.UG - 10.0 * kv) / TAU
        worst = max(abs(src.get(c, [0.0])[0] / tot - share.get(c, 0.0)) for c in set(src) | set(share)) if tot else 1.0
        print("  k6: release step %d, %d SRC cells, source x %.16e, closed form %.16e (rel %.2e), worst share %.2e; "
              "cells %s" % (first, len(src), tot, want_tot, it.rel(tot, want_tot), worst, sorted(share)))
        if it.rel(tot, want_tot) > 1e-10 or worst > 1e-12:
            fails.append("K6: the stage-1 source %r (closed form %.16e), share per cell off by %.3e: %r" %
                         (tot, want_tot, worst, {c: src.get(c, [0.0])[0] / tot for c in sorted(src) if tot}))

it.finish(fails, "step-inj-offer", "a release is in the offer of its step, and only an offer between steps makes one")

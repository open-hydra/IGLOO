#!/usr/bin/env python3
"""step-inj-train: the release train of 401 sites on a ballistic box against the release rule's closed form.

Deck J: tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1 (face 1 inlet, 401, field 1 0.34/0.66, gas 1.2
kg/m^3 at 10 m/s along x: a site's rate 0.34/0.66 x 1.2 x 10 x 6.25e-4 kg/s); NoDrag, NoHeat (every parcel at its
release velocity from its point), particle-format binary, `stepdrive run 3 <dt> <steps>`, one thread. tau_res =
(0.0375 - 1e-8)/10.
  A  N = 3, dt = 3.75e-5 (the nominal cadence 0.0375/10/4 over 25), 1000 steps: a release every 25 steps from step
     26, 156 releases, mass rate x 25 dt
  B  N = 3, dt = 1e-4 (does not divide the cadence), 400 steps: every 10 steps from step 11, 156 releases
  E  N = 1, dt = 3.75e-5, 1000 steps: every 50 steps from step 51, 76 releases
  G  B with G = 0.5 kg/s/m^2 in field 10 of every 401 record: the rate krho (rho u + G) A, M = 10 dt of it
  R  B with the Rosin-Rammler law (x0 = 2 rp, n = 2.5): each release's d_p = x0 (-ln u)^(1/2.5), u the first
     uniform of its own stream (seed 42, family 1, its ID: tools/inj_tools.first_uniform), m_p and N from it
  X  B in particle-format ascii: injection-A.dat = B's injection-A.bin through scripts/igloo_particles.py, byte for
     byte; 5 steps (no release yet), ascii and binary: the text file holds its two header lines, the binary one its
     header and no row
  L1 a planar slab (--nz 1: two sites (1, 1, m, 1)), B's timeline: 78 releases, M = 10 dt krho rho u A, A = dy dz
  L2 L1 with the release direction (cos 0.8, 0, sin 0.8) (--alpha 0 --beta 0.8): on one cell layer the chord runs
     against the lateral faces, tau_res = (0.0375 - 1e-8)/(10 cos 0.8): every 14 steps from step 15, 56 releases
  V  B's deck through `stepdrive vary 3 1e-4,6e-5 500 ... 0.25 5`: dt 1e-4 at odd steps, 6e-5 at even ones, and
     before the offer of step s the inlets' mdotGas and uGasFace at f(s) = 1 + 0.25 mod(s - 1, 5) times their set-up
     values: each release mass the sum of rate f(s) dt_s since the site's last release, the cadence from the speed
     10 f(s) handed before that offer, the release speed 10 f(s); 264 releases from step 9, gaps of 6 to 9 steps
  D2 B at gas order 2 (the candidates and parcels in their dual cells at each offer, NoDrag): B's train and books
  M2 B on two materials: --families 2 with phase.txt `A 1`, `B 1` (family 1 = A, family 2 = B), B's records at
     field 1 0.3469 (A's 0.6939) and the Rosin-Rammler law (x0 = 2 x 1.189e-5, n = 2.5), B's density 1000: per
     material its own release record (injection-A.bin, injection-B.bin) against release_train at its own rate, IDs
     from 1, B's d_p from its stream (family 2), m_p at its density; its exit record; stepdrive's INJM lines
     (injected_totals(m)): mass + pending = 4 rate_m (sum of dt), momentum x = 10 mass
  T1 the release record's rows (injection-A.bin) = tools/inj_tools.release_train's releases: count, clock, site,
     ID (the first is 1: no population file), X Y Z = the site's POINT bit for bit and the closed form to 1e-12 m;
     M to 1e-12 relative
  T2 U V W = the release velocity (1e-11 m/s), T = 600 K, d_p = 1.189e-5 m (R: the stream's, 1e-13), m_p = pi/6
     2950 d_p^3, N = M / m_p, each to 1e-12 relative
  T3 at every step: INJ mass + pending = sites x the sum of rate f(s) dt_s to 1e-12 relative; momentum x = the sum
     of M U at release; energy = the sum of M (h + |v|^2/2) at release, h from the first release (1e-12 relative),
     h within 1e-6 relative of 1250 x 600 J/kg
  T4 the exit record (outloc-A.bin) = release_train's exits (count, IDs, M to 1e-12); at every step the parcels'
     mass (STEP) = released - exited to 1e-12 of the released mass (not L2: its parcels leave the layer's plane)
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
BOX = ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1]
SLAB = ["--nx", 4, "--ny", 2, "--nz", 1, "--kv", 1, "--kt", 1]
BETA = 0.8
VARS = ' variables="X","Y","Z","U","V","W","T","d<sub>p</sub>","m<sub>p</sub>","M","N","ID","time"'
ZONE = 'Zone T="Mat A releases"'
deckJ = it.make_deck(os.path.join(OUT, "deck-j"), BOX)
deckG = it.make_deck(os.path.join(OUT, "deck-g"), BOX)
it.rewrite_inlets(deckG, lambda m, n, p: (401, " ".join(p.split()[:9] + ["5.0E-01"])))
deckR = it.make_deck(os.path.join(OUT, "deck-r"), BOX + ["--law", 2.5, "RosinRammler"])
deckS = it.make_deck(os.path.join(OUT, "deck-s"), SLAB)
deckW = it.make_deck(os.path.join(OUT, "deck-w"), SLAB + ["--alpha", 0.0, "--beta", BETA])
DT_A = 0.0375 / 10.0 / 4 / 25


def rr_diameter(ID):
    return it.D_P * (-math.log(it.first_uniform(1, ID))) ** (1.0 / 2.5)


def train_leg(tag, deck, N, dt, n, nrel, gap, first, ny=2, nz=2, rate=None, vel=(10.0, 0.0, 0.0), dlaw=None,
              exits=True, fmt="binary", dt2=None, vary=None, drag="NoDrag", order=1):
    """One leg: the run, then T1-T4 against release_train (sites in pinning order, speed vel[0] along x). dt2: the
    step at even steps; vary (a, p): stepdrive vary's law f(s) = 1 + a mod(s - 1, p); gap None: gaps not fixed."""
    dd = it.write_case(os.path.join(OUT, tag), deck, "train " + tag, bc="parcels-per-cell = %d" % N, fmt=fmt,
                       drag=drag, order=order)
    dt2 = dt if dt2 is None else dt2
    dts = [dt if k % 2 == 1 else dt2 for k in range(1, n + 1)]
    fac = None if vary is None else (lambda k: 1.0 + vary[0] * ((k - 1) % vary[1]))
    args = (["run", 3, repr(dt), n, "OUTPUT/end.bin"] if vary is None else
            ["vary", 3, "%r,%r" % (dt, dt2), n, "OUTPUT/end.bin", vary[0], vary[1]])
    rc, out, err, log = it.leg(drv, dd, args, tag, threads=1, fails=fails)
    if rc != 0 or fmt != "binary":
        return dd
    sites = it.site_order(ny, nz)
    rate = it.rate_401(ny, nz) if rate is None else rate
    d = it.parse(log)
    want, wext = it.release_train(4, sites, N, dts, rate, v=vel[0], fac=fac)
    got = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
    steps = sorted(set(r["step"] for r in want))
    gaps = sorted(set(b - a for a, b in zip(steps, steps[1:])))
    if len(want) != nrel or steps[0] != first or (gap is not None and gaps != [gap]):
        fails.append("%s: the oracle's train %d releases from step %d, gaps %s (expected %d, %d, %s)" %
                     (tag, len(want), steps[0], gaps, nrel, first, gap))
    print("  %s: %d release rows, %d expected (first step %d, gaps %s, first mass %.12e kg)" %
          (tag, len(got), len(want), first, gaps, want[0]["M"]))
    if vary is not None:
        vl = {int(w[1]): (float(w[2]), float(w[3])) for w in (ln.split() for ln in log) if w and w[0] == "VARY"}
        if sorted(vl) != list(range(1, n + 1)) or any(vl[k][0] != fac(k) or it.rel(vl[k][1], dts[k - 1]) > 1e-15
                                                       for k in vl):
            fails.append("%s: the VARY lines (factor, dt) do not follow the law: %r" %
                         (tag, [vl.get(k) for k in (1, 2)]))
    if len(got) != len(want):
        fails.append("T1 %s: %d release rows, expected %d" % (tag, len(got), len(want)))
        return dd
    if got[0]["ID"] != 1:
        fails.append("T1 %s: the first release has ID %d, expected 1 (no population file)" % (tag, got[0]["ID"]))
    for r, w in zip(got, want):
        m, nn = sites[w["site"]]
        pts = d["POINT"].get((1, 1, w["site"] + 1))
        if not pts:
            fails.append("T1 %s: no POINT line of site %d in the step log" % (tag, w["site"] + 1))
            break
        pt = pts[0]
        f = 1.0 if fac is None else fac(w["step"])
        bad = []
        if r["ID"] != w["ID"] or it.rel(r["time"], w["t"]) > 1e-12:
            bad.append("ID %d time %.16e, expected %d %.16e" % (r["ID"], r["time"], w["ID"], w["t"]))
        if [r["X"], r["Y"], r["Z"]] != pt or max(abs(a - b) for a, b in zip(pt, it.point(m, nn, ny, nz))) > 1e-12:
            bad.append("position %r, the site's point %r" % ([r["X"], r["Y"], r["Z"]], pt))
        if it.rel(r["M"], w["M"]) > 1e-12:
            bad.append("M %.16e, expected %.16e" % (r["M"], w["M"]))
        dp, dtol = (it.D_P, 1e-12) if dlaw is None else (dlaw(r["ID"]), 1e-13)
        if (max(abs(r[k] - f * c) for k, c in zip(("U", "V", "W"), vel)) > 1e-11 or it.rel(r["T"], 600.0) > 1e-12
                or it.rel(r["d_p"], dp) > dtol or it.rel(r["m_p"], it.parcel_mass(r["d_p"])) > 1e-12
                or it.rel(r["N"], r["M"] / r["m_p"]) > 1e-12):
            bad.append("U V W T d_p m_p N %r, d_p expected %.16e" % ([r[k] for k in ("U", "V", "W", "T", "d_p", "m_p",
                                                                                     "N")], dp))
        if bad:
            fails.append("T1/T2 %s release ID %d: %s" % (tag, w["ID"], "; ".join(bad)))
            break
    tsum = 0.0
    speed = math.sqrt(sum(c * c for c in vel))
    h = None
    ext = it.rows(os.path.join(dd, "OUTPUT", "outloc-A.bin"))
    if exits and ([r["ID"] for r in ext] != [w["ID"] for w in wext] or
                  any(it.rel(r["M"], w["M"]) > 1e-12 for r, w in zip(ext, wext))):
        fails.append("T4 %s: exit IDs %r, expected %r" % (tag, [r["ID"] for r in ext][:6], [w["ID"] for w in wext][:6]))
    for s in range(1, n + 1):
        tsum += (1.0 if fac is None else fac(s)) * dts[s - 1]
        inj = d["INJ"].get(s)
        if inj is None:
            fails.append("T3 %s: no INJ line at step %d" % (tag, s))
            break
        if it.rel(inj[0] + inj[5], len(sites) * rate * tsum) > 1e-12:
            fails.append("T3 %s step %d: released + pending %.16e, expected %.16e" % (tag, s, inj[0] + inj[5],
                                                                                      len(sites) * rate * tsum))
            break
        if inj[0] > 0.0:
            done = [w for w in want if w["step"] <= s]
            fk = [1.0 if fac is None else fac(w["step"]) for w in done]
            if h is None:
                h = inj[4] / inj[0] - 0.5 * (speed * fk[0]) ** 2
            mom = sum(w["M"] * vel[0] * q for w, q in zip(done, fk))
            en = sum(w["M"] * (h + 0.5 * (speed * q) ** 2) for w, q in zip(done, fk))
            if it.rel(inj[1], mom) > 1e-12 or it.rel(inj[4], en) > 1e-12:
                fails.append("T3 %s step %d: momentum %.16e, energy %.16e of mass %.16e (expected %.16e, %.16e)" %
                             (tag, s, inj[1], inj[4], inj[0], mom, en))
                break
        exited = sum(w["M"] for w in wext if w["step"] <= s)
        held = d["STEP"].get(s, [None, None, float("nan")])[2]
        if exits and not abs(held - (inj[0] - exited)) <= 1e-12 * max(inj[0], 1e-300):
            fails.append("T4 %s step %d: parcels' mass %r, released - exited %.16e" % (tag, s, held, inj[0] - exited))
            break
    if h is None or it.rel(h, 1250.0 * 600.0) > 1e-6:
        fails.append("T3 %s: the specific enthalpy at release %r, expected 750000 J/kg" % (tag, h))
    if d["INJ"].get(0) != [0.0] * 6:
        fails.append("T3 %s: INJ at START %r, expected zeros" % (tag, d["INJ"].get(0)))
    return dd


train_leg("A", deckJ, 3, DT_A, 1000, 156, 25, 26)
ddB = train_leg("B", deckJ, 3, 1e-4, 400, 156, 10, 11)
train_leg("E", deckJ, 1, DT_A, 1000, 76, 50, 51)
train_leg("G", deckG, 3, 1e-4, 400, 156, 10, 11, rate=it.rate_401(2, 2, G=0.5))
train_leg("R", deckR, 3, 1e-4, 400, 156, 10, 11, dlaw=rr_diameter)
train_leg("L1", deckS, 3, 1e-4, 400, 78, 10, 11, nz=1)
train_leg("L2", deckW, 3, 1e-4, 400, 56, 14, 15, nz=1, vel=(10.0 * math.cos(BETA), 0.0, 10.0 * math.sin(BETA)),
          exits=False)

train_leg("V", deckJ, 3, 1e-4, 500, 264, None, 9, dt2=6e-5, vary=(0.25, 5))
train_leg("D2", deckJ, 3, 1e-4, 400, 156, 10, 11, order=2)


def m2_leg():
    """M2: B's timeline on two materials, each against release_train at its own rate."""
    deck, kr = it.two_material_deck(os.path.join(OUT, "deck-m2"), BOX)
    dd = it.write_case(os.path.join(OUT, "M2"), deck, "train M2, two materials", bc="parcels-per-cell = 3",
                       extra=it.GPB2)
    rc, out, err, log = it.leg(drv, dd, ["run", 3, repr(1e-4), 400, "OUTPUT/end.bin"], "M2", threads=1, fails=fails)
    if rc != 0:
        return
    d = it.parse(log)
    injm = it.injm(log)
    sites = it.site_order(2, 2)
    laws = (("A", 2950.0, lambda ID: it.D_P), ("B", 1000.0,
            lambda ID: 2 * it.D_P * (-math.log(it.first_uniform(2, ID))) ** (1.0 / 2.5)))
    for m, (mat, rho, dlaw) in enumerate(laws, 1):
        rate = it.rate_401(2, 2, krho=kr[m - 1])
        want, wext = it.release_train(4, sites, 3, [1e-4] * 400, rate)
        got = it.rows(os.path.join(dd, "OUTPUT", "injection-%s.bin" % mat))
        ext = it.rows(os.path.join(dd, "OUTPUT", "outloc-%s.bin" % mat))
        print("  M2 %s: field 1 %.12e, %d release rows (%d expected), %d exits (%d expected), mass %.12e kg" %
              (mat, kr[m - 1], len(got), len(want), len(ext), len(wext), want[0]["M"]))
        if len(got) != len(want) or not want:
            fails.append("M2 %s: %d release rows in injection-%s.bin, expected %d" % (mat, len(got), mat, len(want)))
            continue
        for r, w in zip(got, want):
            pts = d["POINT"].get((m, 1, w["site"] + 1))
            dp = dlaw(w["ID"])
            if (not pts or r["ID"] != w["ID"] or it.rel(r["time"], w["t"]) > 1e-12 or it.rel(r["M"], w["M"]) > 1e-12
                    or [r["X"], r["Y"], r["Z"]] != pts[0] or abs(r["U"] - 10.0) > 1e-11 or it.rel(r["T"], 600.0) > 1e-12
                    or it.rel(r["d_p"], dp) > 1e-13 or it.rel(r["m_p"], it.parcel_mass(r["d_p"], rho)) > 1e-12
                    or it.rel(r["N"], r["M"] / r["m_p"]) > 1e-12):
                fails.append("M2 %s release ID %d: %r against ID %d, t %.16e, M %.16e, d_p %.16e" %
                             (mat, w["ID"], r, w["ID"], w["t"], w["M"], dp))
                break
        if [r["ID"] for r in ext] != [w["ID"] for w in wext] or any(it.rel(r["M"], w["M"]) > 1e-12
                                                                    for r, w in zip(ext, wext)):
            fails.append("M2 %s: exit IDs %r, expected %r" % (mat, [r["ID"] for r in ext][:6],
                                                             [w["ID"] for w in wext][:6]))
        tsum = 0.0
        for s in range(1, 401):
            tsum += 1e-4
            q = injm.get((s, m))
            mass = sum(w["M"] for w in want if w["step"] <= s)
            if (q is None or it.rel(q[0] + q[5], 4 * rate * tsum) > 1e-12 or
                    (mass > 0.0 and (it.rel(q[0], mass) > 1e-12 or it.rel(q[1], 10.0 * mass) > 1e-12))):
                fails.append("M2 %s step %d: INJM %r, expected released %.16e, released + pending %.16e, momentum "
                             "10 x released" % (mat, s, q, mass, 4 * rate * tsum))
                break


m2_leg()

# X: the text record against the binary one through the converter; a run of 5 steps holds the header only
ddX = train_leg("X", deckJ, 3, 1e-4, 400, 156, 10, 11, fmt="ascii")
binB = os.path.join(ddB, "OUTPUT", "injection-A.bin")
txtX = os.path.join(ddX, "OUTPUT", "injection-A.dat")
if os.path.isfile(binB) and os.path.isfile(txtX):
    head, rows = it.ipf.read(binB)
    conv = os.path.join(ddX, "OUTPUT", "injection-A.from-bin.dat")
    it.ipf.to_tec(head, rows, conv)
    a, b = open(txtX, "rb").read(), open(conv, "rb").read()
    lines = a.decode(errors="replace").split("\n")
    print("  X: text %d bytes, converted %d bytes, equal %s" % (len(a), len(b), a == b))
    if a != b or lines[:2] != [VARS, ZONE] or len(lines) != 156 + 3:
        fails.append("X: the text release record differs from the converted binary one, or its header %r" % lines[:2])
else:
    fails.append("X: no text release record or no binary one of leg B")
for fmt in ("ascii", "binary"):
    dd = it.write_case(os.path.join(OUT, "x5-" + fmt), deckJ, "header only", fmt=fmt)
    rc = it.leg(drv, dd, ["run", 3, 1e-4, 5, "OUTPUT/end.bin"], "x5-" + fmt, threads=1, fails=fails)[0]
    if rc != 0:
        continue
    if fmt == "ascii":
        f = os.path.join(dd, "OUTPUT", "injection-A.dat")
        txt = open(f).read().split("\n") if os.path.isfile(f) else None
        if txt != [VARS, ZONE, ""]:
            fails.append("X: a 5-step text run's release record %r, expected its two header lines" % txt)
    else:
        f = os.path.join(dd, "OUTPUT", "injection-A.bin")
        head, rows = it.ipf.read(f) if os.path.isfile(f) else (None, [])
        if head is None or len(rows) != 0 or head["zone"] != ZONE or head["variables"] != VARS:
            fails.append("X: a 5-step binary run's release record: header %r, %d rows" % (head, len(rows)))

it.finish(fails, "step-inj-train", "release times, masses, points and books of the release rule, three steps")

#!/usr/bin/env python3
"""step-wedge-wall: a step that ends past a wall (300) off the axis plane of an axisymmetric wedge, on
tests/infrastructure/wedge-axis-row's deck (20 x 8 cells, x in [0, 0.1], r up to 0.04, 1 degree; uniform gas u = 5 m/s,
mil 2e-5; outer face 4 = 300), gas order 2, Stokes drag (tau = rho_p d^2/(18 mu) = 2.95 s), no heat. One parcel of
N = 1 (d 0.6 mm) in the outer cell row: x0 0.03 + 0.137 dx, y0 0.0365, z0 1.2741e-4 (azimuth 0.2 delta),
v0 (0.5, 0.4498, 0.022966); a step of 0.01 s carries it 1 mm past the outer facet y_f = 0.04 cos(delta/2), at azimuth
0.499 delta.
  F0  the closed form: the step's rows (the Stokes rate in a uniform axial gas, which no mirror and no turn changes),
      the mirror image about y = y_f, that image turned back into the sector by n = nint(theta/delta) sectors; the
      image lies outside the sector by X, 0 < X <= 2 pen tan(delta/2) (pen the end's distance past the facet): the
      leg reaches a mirror that leaves the sector
  F1  `stepdrive run p 0.01 1 OUTPUT/end.bin` for p = 1, 3: TAU against tau (1e-12 of it); the parcel's end state
      (PARCEL) against the closed form (1e-12 m, 1e-12 m/s); its azimuth |theta| <= delta/2 (1 + 1e-9)
  F2  p = 3, one thread: `run 3 0.01 2 OUTPUT/a.bin`, `run 3 0.01 1 OUTPUT/mid.bin`, then `run 3 0.01 1 OUTPUT/b.bin
      OUTPUT/mid.bin`: each exits 0 and b.bin = a.bin (bytes)
  F3  the corner cell (1, 8), x-min and outer faces both 300, gas order 1 (at gas order 2 the parcel's dual cell takes
      the x = 0 wall's mirror ghost, u = -5 m/s, and the gas it samples is not the uniform 5 m/s): a parcel from (0.002,
      0.039, 2.04205e-4) (azimuth 0.3 delta) at v (-0.202, 0.199848, 0.015287) ends one step (p = 1, dt 0.01) 1.0e-3 m
      past the outer facet and 2e-5 m past x = 0, at azimuth 0.499 delta. The facet is met first; its image lies past
      x = 0, so no cell holds it and the chord goes on from the facet (mirrorChord); that chord meets the +delta/2 plane
      (t 0.80) before x = 0 (t 0.98), whose 200 face turns the image by one sector inside the relocation, with x
      still < 0; the relocation goes on from the facet to the turned end, meets x = 0 (t 0.98) and mirrors it there. The
      end is the image in both planes, turned into the sector: one PARCEL line, no FREE line, the state against that
      closed form (1e-12 m, 1e-12 m/s), the slot in cell (1,1,8,1) of the population file; one thread, 2 steps against
      1 + 1 through the binary population (bytes). At p = 2 and 3 stage 2 looks up the state of stage 1, the end above:
      the facet's mirror, the turn, then x = 0's mirror in one lookup; the closed form's stage rows (a state past x = 0
      takes the rate of its image there, the gas -5 m/s on its side; the facet's mirror and the turns leave the Stokes
      rate unchanged), printed stage by stage, against the end state (1e-12 m, 1e-12 m/s)
  F4  two chords that span cells, one stage, gas order 1: the facet's mirror in the cell of the chord's start, its image
      turned at a k-face in another cell, then x = 0's mirror: a (0.008, 0.03949975935, 1.378807309e-4) at (-0.802,
      0.14987, 0.02056), the turn in the next column; b (0.01428289239, 0.03898785668, -1.054754723e-4) at (-1.43923,
      0.359228, -0.0254266), the turn two columns on, at the -delta/2 plane. Each end inside the sector before its
      mirrors (the image does not depend on their order), its facet image outside it: one PARCEL line, no FREE line,
      the end against the image in both planes turned into the sector (1e-12 m, 1e-12 m/s)
  F5  exits through the outer wall (301) on a step whose end the sector fold turned: tests/standard/swirl-wedge's deck
      (r up to 0.99, dx 0.01), no drag, gas order 1, [IGLOO-Erosion] Oka (erosion/wall-laws's constants, one material);
      a parcel at x 0.5 + 0.137 dx, one step of 0.05 s, the end turned by one sector: a from r 0.985, azimuth 0.4 delta,
      meridian velocity (0, 0.12, 0.25), crosses the +delta/2 plane before the facet; b from r 0.986, azimuth 0.44
      delta, (0.1, 0.4, 0.06), meets the facet first. The closed form: the chord turned alike at both ends into the
      frame of the sector it is in when it meets the wall (by the order of the two crossings on the step's chord): a
      one sector, b none. `stepdrive impact 1 0.05 1`: the
      exit record (outloc) bc 301, its point (1e-12 m) and alpha, the chord's angle from the facet normal (1e-9 degree;
      the rounding of a chord of 0.014 m among coordinates of 1 m gives 1e-12 degree), |u_p| = |v| (1e-12 of it); the
      IMPACT line's velocity, v turned by the sector (1e-12 m/s); wall.tec: one wall cell hit, its g-ero / g-A the Oka
      ratio at that velocity (1e-12 of it)
  F6  an exit through x = 0.1 (400) after the facet's mirror and a turn inside the relocation: a parcel from (0.0975,
      0.0395, azimuth 0.2 delta) whose one-stage chord (gas order 1) ends past x = 0.1 and 3.5e-3 m past the facet at
      azimuth 0.49 delta; the facet first (0.125 of the chord), its image at 0.584 delta, whose chord from the facet
      meets the +delta/2 plane (0.773 of it) before x = 0.1 (0.878). The closed form: that chord from its start set
      back 1e-12 m from the facet (mirrorChord) to the image, its crossing of x = 0.1 turned by the sector;
      `stepdrive impact`: the exit record bc 400, its point (1e-12 m), alpha (1e-9 degree) and |u_p| (1e-12 of it), the
      IMPACT line's velocity, that chord's velocity linear along it at the crossing, turned (1e-12 m/s)
  F7  relocations of two (a) and three (b) turns between the facet's mirror and x = 0's: the end against its image in
      both planes turned into the sector (1e-12 m, m/s)
  FO  the chord followed through the faces in order, 42 legs on seven decks (the deck above; F5's without drag; L1's;
      L1's with face 1 a 300 too; the deck above and L1's with their x faces a 201 pair; L1's as two blocks joined by a
      101 face at x = 1): the facet met in the start's sector with the end a sector over (a), a sector plane then the
      facet (b, c on the minus side), passes near the axis over 17 to 180 sector planes (d), two mirrors with a sector
      plane between (e), the same at two and three stages, where the stages' lookups take the gas (f), exits after
      sector planes and a mirror (g, F8), a wrap or a 101 face, then sector planes, then the outer wall (w1, n1), a
      lookup that wraps or passes the 101 face while its state lies past sector planes (fw2, fn2), x = 0's mirror,
      sector planes and the facet in a lookup (fm2), three mirrors and the planes left (m3), a start on a sector plane
      and a column face at once (edge1): a marcher in the base sector's frame (at a sector plane the rest of the chord
      turned back by the sector, at a 300 face the end mirrored and the chord on from the crossing set back 1e-12 m, at
      a 201 face the chord moved by the period), the kept end (1e-12 m, m/s) or the exit record (point 1e-12 m, alpha
      1e-9 degree, |u_p|), the IMPACT line's velocity (1e-12 m/s) and the face cell it books
  F9  a 201 pair at x = 0 and x = 0.1, face 4 301: a turned step that wraps, then meets the wall in the next sector:
      the exit record bc 301 at the chord's crossing moved by the period, turned by the sector; alpha, |u_p|, the
      IMPACT line's velocity
  L0  the design of the stage lookup L, from the swirl deck's geometry (a guard against a redesign): stage 2's state
      lies past the outer facet; its image outside the sector and 1e-4 m past x = 1; the half-line from the facet's
      crossing to the image meets the +delta/2 plane before x = 1 (t 0.9445 < 0.9867)
  L1  a deck built here: tools/make_wedge_case.py --nx 20 --nr 8 --lx 2.0 (U 1, solid-body swirl OMEGA 0.2, r in
      [0.19, 0.99]) with face 4 (the outer facet) retagged 300, gas order 1; one parcel at (0.97, 0.96, z at azimuth
      0.3 delta), v (0.602, 0.799246, 0.071599), `run 2 0.05 1`: its second stage looks up a state past the wall: the
      mirror, then the k-face's turn in the same lookup. At gas order 1 a stage takes its cell's value turned to the
      lookup state's azimuth (both stages: row 8, W = OMEGA y_c(8)); the end state against the closed form (the stage
      rate of a state past the wall: the mirrored rate of its image, exact by the turn's equivariance; the end turned
      after its own mirror) to 1e-12 m and 1e-12 m/s
  X3  three mirrors at L's facet with sector planes between, then one more pass (L; LX: L with x = 2 a wall 301), one
      stage, dt 0.05, the FO marcher: an exit there (x = 2, the inner wall 301): one IMPACT line and one exit record,
      the code, the face cell (either row on the line between two), the point (1e-12 m; on a sector plane in the frame
      of the copy recorded), alpha (1e-9 degree), Af and |u_p| (1e-12 relative), the impact velocity (1e-12 of |v|),
      no 'no cell holds' warning; at a wall wall.tec's one cell hit, g-A and g-ero against M and M E/(Af dt) (1e-12
      relative); a fourth mirror: one record bc 0 at its image (1e-12 m), warning count 1; kept after three: the end
      state
Usage: check.py <stepdrive>"""
import filecmp
import math
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "..", "tools")
sys.path.insert(0, TOOLS)
import inj_tools as it  # noqa: E402
import step_tools as st  # noqa: E402
import ta_outputs as ta  # noqa: E402
import walltec  # noqa: E402
import wedge_tools as wt  # noqa: E402

D = wt.DELTA
R1, NX, LX = 0.04, 20, 0.1                       # wedge-axis-row's make_fixture.py
YF = R1 * math.cos(0.5 * D)
RHO_P, MU = 2950.0, 2.0e-5                       # common/properties.dat's density, the fixture's mil
TAU = RHO_P * wt.D_P ** 2 / (18.0 * MU)
UG = [5.0, 0.0, 0.0]
X0 = [0.03 + 0.137 * LX / NX, 0.0365, 1.2741e-4]
V0 = [0.5, 0.4498, 0.022966]
DT, TOL = 0.01, 1e-12


def closed_form(p):
    """(the image's excess outside the sector, pen, the end state turned into the sector (x, v), its sectors n)."""
    x, v = list(X0), list(V0)
    for c in wt.RKC[p]:
        a = [(UG[i] - v[i]) / TAU for i in range(3)]
        x, v = ([X0[i] + c * (x[i] - X0[i] + DT * v[i]) for i in range(3)],
                [V0[i] + c * (v[i] - V0[i] + DT * a[i]) for i in range(3)])
    pen = x[1] - YF
    im, vi = [x[0], 2.0 * YF - x[1], x[2]], [v[0], -v[1], v[2]]
    exc = abs(im[2]) - im[1] * math.tan(0.5 * D)
    xf, vf, n = wt.fold(im, vi)
    return exc, pen, xf, vf, n


fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
INP = os.path.join(HERE, "INPUT")

for p in (1, 3):
    exc, pen, xf, vf, n = closed_form(p)
    bound = 2.0 * pen * math.tan(0.5 * D)
    print("  F0 p=%d: %.4e m past the facet; the image %.4e m outside the sector (bound %.4e); turned by %d "
          "sector(s)" % (p, pen, exc, bound, n))
    if not (pen > 0.0 and 0.0 < exc <= bound and n != 0):
        fails.append("F0 p=%d: the leg misses a mirror leaving the sector (pen %.3e, excess %.3e, n %d)" % (p, pen, exc,
                                                                                                          n))
    dd = wt.write_leg(os.path.join(OUT, "p%d" % p), "a step past a wall off the axis plane (wedge-axis-row)",
                      [(X0, V0, 1.0)], deck=INP)
    rc, out, err, log = wt.leg(drv, dd, ["run", p, DT, 1, "OUTPUT/end.bin"], "p%d" % p, fails=fails)
    if rc != 0:
        continue
    lg = wt.parse_log(log, "F1 p=%d" % p, fails)
    tau = lg.get("TAU", float("nan"))
    par = lg["PARCEL"]
    if not (abs(tau - TAU) <= TOL * TAU):
        fails.append("F1 p=%d: TAU %r, the Stokes time %r" % (p, tau, TAU))
    if len(par) != 1:
        fails.append("F1 p=%d: %d PARCEL lines, expected 1" % (p, len(par)))
        continue
    s = par[0]["x"] + par[0]["v"]
    ex = max(abs(a - b) for a, b in zip(s[0:3], xf))
    ev = max(abs(a - b) for a, b in zip(s[3:6], vf))
    th = math.atan2(s[2], s[1])
    print("  F1 p=%d: end state against the closed form x %.1e m, v %.1e m/s; azimuth %.6f delta" % (p, ex, ev, th / D))
    if not (ex <= TOL and ev <= TOL):
        fails.append("F1 p=%d: the end state %r differs from the turned image %r by x %.3e m, v %.3e m/s" % (
            p, s, xf + vf, ex, ev))
    if not (abs(th) <= 0.5 * D * (1.0 + 1e-9)):
        fails.append("F1 p=%d: the end azimuth %.9f delta lies outside the sector" % (p, th / D))

dd = wt.write_leg(os.path.join(OUT, "restart"), "a restart after a mirror that leaves the sector", [(X0, V0, 1.0)],
                  deck=INP)
ok = True
for tag, args in (("two", ["run", 3, DT, 2, "OUTPUT/a.bin"]), ("one", ["run", 3, DT, 1, "OUTPUT/mid.bin"]),
                  ("next", ["run", 3, DT, 1, "OUTPUT/b.bin", "OUTPUT/mid.bin"])):
    rc, out, err, _ = wt.leg(drv, dd, args, tag, threads=1, expect_rc=None)
    line = next((ln.strip() for ln in out.splitlines() if "[FAIL]" in ln), "")
    if rc != 0:
        ok = False
        fails.append("F2: %s exits %d%s" % (" ".join(str(a) for a in args), rc, (": " + line) if line else ""))
if ok:
    fa, fb = os.path.join(dd, "OUTPUT", "a.bin"), os.path.join(dd, "OUTPUT", "b.bin")
    same = os.path.isfile(fa) and os.path.isfile(fb) and filecmp.cmp(fa, fb, shallow=False)
    print("  F2: 2 steps against 1 + 1 through the binary population: %s" % ("equal bytes" if same else "DIFFER"))
    if not same:
        fails.append("F2: the end population of 1 + 1 steps differs from that of 2 steps")

# F3: the corner
A3, V3, DT3 = [0.002, 0.039, 2.04205e-4], [-0.202, 0.199848, 0.015287], 0.01


def corner_rate(x, v):
    """The Stokes rate of a state on the corner deck at gas order 1: past x = 0 that of its image there (the gas
    -5 m/s on the parcel's side); the facet's mirror and the turns leave it unchanged."""
    g = [-UG[0] if x[0] < 0.0 else UG[0], UG[1], UG[2]]
    return [(g[i] - v[i]) / TAU for i in range(3)]


def image_end(x, v):
    """An end state mirrored at y = y_f and at x = 0 where it lies past them, then turned into the sector."""
    x, v = list(x), list(v)
    if x[1] > YF:
        x[1], v[1] = 2.0 * YF - x[1], -v[1]
    if x[0] < 0.0:
        x[0], v[0] = -x[0], -v[0]
    return wt.fold(x, v)


def corner_end(p=1, x0=A3, v0=V3):
    """The stage states of p stages from (x0, v0) (each stage's rate at the previous stage's state), the end, its
    image turned into the sector (x, v, sectors)."""
    x, v, stages = list(x0), list(v0), []
    for c in wt.RKC[p]:
        a = corner_rate(x, v)
        x, v = ([x0[i] + c * (x[i] - x0[i] + DT3 * v[i]) for i in range(3)],
                [v0[i] + c * (v[i] - v0[i] + DT3 * a[i]) for i in range(3)])
        stages.append((list(x), list(v)))
    xf, vf, n = image_end(x, v)
    return stages, x, xf, vf, n


def impacts(log):
    """The IMPACT lines of a stepdrive impact log: [(code, cell (b, f, i, j), point, impact velocity)]."""
    out = []
    for ln in log:
        w = ln.split()
        if len(w) == 16 and w[0] == "IMPACT":
            try:
                out.append((int(w[5]), tuple(int(q) for q in w[6:10]), [float(q) for q in w[10:13]],
                            [float(q) for q in w[13:16]]))
            except ValueError:
                pass
    return out


def judge_impact(tag, log, vimp):
    """One IMPACT line, its velocity against vimp to TOL."""
    imp = impacts(log)
    if len(imp) != 1:
        fails.append("%s: %d IMPACT line(s), expected 1" % (tag, len(imp)))
        return
    dv = max(abs(a - b) for a, b in zip(imp[0][3], vimp))
    print("  %s: IMPACT code %d cell %s, its velocity %.1e m/s from the closed form" % (tag, imp[0][0], imp[0][1], dv))
    if not dv <= TOL:
        fails.append("%s: the impact velocity %r, the closed form %r (%.3e m/s)" % (tag, imp[0][3], vimp, dv))


def judge_end(tag, log, xf, vf):
    """One PARCEL line, no FREE line, the end state against (xf, vf) to TOL."""
    lg = wt.parse_log(log, tag, fails)
    print("  %s: %d PARCEL line(s), %d FREE line(s)" % (tag, len(lg["PARCEL"]), len(lg["FREE"])))
    if len(lg["PARCEL"]) != 1 or lg["FREE"]:
        fails.append("%s: the parcel is not kept: %d PARCEL line(s), %d FREE line(s)" % (tag, len(lg["PARCEL"]),
                                                                                      len(lg["FREE"])))
        return
    r = lg["PARCEL"][0]
    ex = max(abs(a - b) for a, b in zip(r["x"], xf))
    ev = max(abs(a - b) for a, b in zip(r["v"], vf))
    print("  %s: the end against the closed form x %.1e m, v %.1e m/s" % (tag, ex, ev))
    if not (ex <= TOL and ev <= TOL):
        fails.append("%s: the end state %r differs from the closed form %r by x %.3e m, v %.3e m/s" % (
            tag, r["x"] + r["v"], xf + vf, ex, ev))


_, e3, xf3, vf3, n3 = corner_end()
print("  F3: the end %.3e m past the facet and %.1e m past x = 0 at azimuth %.6f delta; its image in both planes "
      "turned by %d sectors" % (e3[1] - YF, -e3[0], wt.theta(e3) / D, n3))
dd = wt.write_leg(os.path.join(OUT, "corner"), "a step past two walls of a corner cell", [(A3, V3, 1.0)], deck=INP,
                  order=1)
rc, out, err, log = wt.leg(drv, dd, ["run", 1, DT3, 1, "OUTPUT/c1.bin"], "corner", threads=1, fails=fails)
if rc == 0:
    judge_end("F3 p=1", log, xf3, vf3)
    try:
        _, _, mats = st.decode_pop(os.path.join(dd, "OUTPUT", "c1.bin"))
        cells = [sl["i"] for sl in mats[0][1][0][1] if sl["time"] >= 0.0]
    except (OSError, ValueError, IndexError, KeyError) as exc:
        cells = None
        fails.append("F3: OUTPUT/c1.bin unreadable: %s" % exc)
    if cells is not None and cells != [[1, 1, 8, 1]]:
        fails.append("F3: the population file's live slots name the cells %r, expected [[1, 1, 8, 1]]" % cells)
    runs = [(["run", 1, DT3, 2, "OUTPUT/c2.bin"], "corner-2"),
            (["run", 1, DT3, 1, "OUTPUT/c3.bin", "OUTPUT/c1.bin"], "corner-1+1")]
    for args, tag in runs:
        rc2, out2, err2, _ = wt.leg(drv, dd, args, tag, threads=1, expect_rc=None)
        line = next((ln.strip() for ln in out2.splitlines() if "[FAIL]" in ln), "")
        if rc2 != 0:
            fails.append("F3: %s exits %d: %s" % (" ".join(str(a) for a in args), rc2, line))
    fa, fb = os.path.join(dd, "OUTPUT", "c2.bin"), os.path.join(dd, "OUTPUT", "c3.bin")
    same = os.path.isfile(fa) and os.path.isfile(fb) and filecmp.cmp(fa, fb, shallow=False)
    print("  F3: 2 steps against 1 + 1 through the binary population: %s" % ("equal bytes" if same else "DIFFER"))
    if not same:
        fails.append("F3: OUTPUT/c3.bin (1 + 1 steps) is not OUTPUT/c2.bin (2 steps)")
for p in (2, 3):
    stages, xe, xf, vf, n = corner_end(p)
    for k, (xs, vs) in enumerate(stages, 1):
        print("  F3 p=%d stage %d: x (%.10e, %.10e, %.10e) v (%.10e, %.10e, %.10e); %.3e m past the facet, %.3e m past "
              "x = 0, azimuth %.6f delta" % ((p, k) + tuple(xs) + tuple(vs) + (xs[1] - YF, -xs[0], wt.theta(xs) / D)))
    if not (stages[0][0][1] > YF and stages[0][0][0] < 0.0 and abs(wt.theta(xe)) < 0.5 * D):
        fails.append("F3 p=%d: stage 2 does not look up a state past both planes, or the end leaves the sector before "
                     "its mirror" % p)
    dd = wt.write_leg(os.path.join(OUT, "corner-p%d" % p), "a corner step of %d stages" % p, [(A3, V3, 1.0)], deck=INP,
                      order=1)
    rc, out, err, log = wt.leg(drv, dd, ["run", p, DT3, 1, "OUTPUT/end.bin"], "corner-p%d" % p, threads=1, fails=fails)
    if rc == 0:
        judge_end("F3 p=%d" % p, log, xf, vf)

# F4: chords that span cells, the turn of the facet's image in another cell than the chord's start
F4 = (("a", [0.008, 0.03949975935, 1.378807309e-4], [-0.802, 0.14987, 0.02056]),
      ("b", [0.01428289239, 0.03898785668, -1.054754723e-4], [-1.43923, 0.359228, -0.0254266]))
TF = math.tan(0.5 * D)
for name, x0, v0 in F4:
    _, xe, xf, vf, n = corner_end(1, x0, v0)
    sf = (YF - x0[1]) / (xe[1] - x0[1])
    pf = [x0[i] + sf * (xe[i] - x0[i]) for i in range(3)]
    im = [xe[0], 2.0 * YF - xe[1], xe[2]]
    sg = math.copysign(1.0, im[2])
    tk = (sg * TF * pf[1] - pf[2]) / ((im[2] - pf[2]) - sg * TF * (im[1] - pf[1]))
    xk = pf[0] + tk * (im[0] - pf[0])
    cs, cf, ck = int(x0[0] / (LX / NX)) + 1, int(pf[0] / (LX / NX)) + 1, int(xk / (LX / NX)) + 1
    print("  F4 %s: start in column %d, the facet at x %.6f (column %d), its image at azimuth %.6f delta turned at "
          "x %.6f (column %d, t %.4f); the end at azimuth %.6f delta, %.2e m past x = 0" % (
              name, cs, pf[0], cf, wt.theta(im) / D, xk, ck, tk, wt.theta(xe) / D, -xe[0]))
    if not (xe[0] < 0.0 < xk and abs(wt.theta(xe)) < 0.5 * D < abs(wt.theta(im)) and 0.0 < tk < 1.0 and cf == cs
            and ck != cf):
        fails.append("F4 %s: the leg does not turn the facet's image in another cell than the chord's start" % name)
    dd = wt.write_leg(os.path.join(OUT, "span-" + name), "a chord over two cells past two walls", [(x0, v0, 1.0)],
                      deck=INP, order=1)
    rc, out, err, log = wt.leg(drv, dd, ["run", 1, DT3, 1, "OUTPUT/end.bin"], "span-" + name, threads=1, fails=fails)
    if rc == 0:
        judge_end("F4 " + name, log, xf, vf)

# F5: exits through the outer wall on a step whose end the sector fold turned, the wall met after the plane (a) and
# before it (b)
SWI = os.path.join(HERE, "..", "..", "standard", "swirl-wedge", "INPUT")
YFS = wt.R1 * math.cos(0.5 * D)
DT5 = 0.05
F5 = (("a", 0.4 * D, 0.985, [0.0, 0.12, 0.25]), ("b", 0.44 * D, 0.986, [0.1, 0.4, 0.06]))
ERO = """
[IGLOO-Erosion]
model        = Oka
wall-density = 1800.0
Hv           = 1.43
a            = 0.05
b            = 1.2
K            = 65.0
k1           = -0.12
k2-s         = 2.3
k2-q         = 0.038
k3           = 0.19
n1-s         = 0.71
n1-q         = 0.14
n2-s         = 2.4
n2-q         = -0.94
v-ref        = 104.0
D-ref        = 326.0e-6
"""
OKA = dict(hv=1.43, a=0.05, b=1.2, K=65.0, k1=-0.12, k2=2.3 * 1.43 ** 0.038, k3=0.19, n1=0.71 * 1.43 ** 0.14,
           n2=2.4 * 1.43 ** -0.94, vref=104.0, dref=326.0e-6)
for name, th5, r5, vm5 in F5:
    x5 = [0.5 + 0.137 * wt.DX, r5 * math.cos(th5), r5 * math.sin(th5)]
    v5 = wt.rot(vm5, th5)
    xe5 = [x5[i] + DT5 * v5[i] for i in range(3)]
    _, _, n5 = wt.fold(xe5, v5)
    sk5 = (TF * x5[1] - x5[2]) / ((xe5[2] - x5[2]) - TF * (xe5[1] - x5[1]))
    s05 = (YFS - x5[1]) / (xe5[1] - x5[1])
    k5 = 0 if s05 < sk5 else n5                        # the frame of the sector the chord is in when it meets the wall
    a5, e5 = wt.rot(x5, -k5 * D), wt.rot(xe5, -k5 * D)
    s5 = (YFS - a5[1]) / (e5[1] - a5[1])
    p5 = [a5[i] + s5 * (e5[i] - a5[i]) for i in range(3)]
    c5 = [e5[i] - a5[i] for i in range(3)]
    al5 = math.degrees(math.acos(c5[1] / math.sqrt(sum(q * q for q in c5))))
    vi5 = wt.rot(v5, -k5 * D)
    sp5 = math.sqrt(sum(q * q for q in v5))
    er5 = ta.erosion_ratio("Oka", sp5, math.asin(abs(vi5[1]) / sp5), wt.D_P, OKA, None, 1800.0)
    print("  F5 %s: the end turned by %d sector(s); the wall at %.4f of the chord, the +delta/2 plane at %.4f: the "
          "impact in the frame of %d sector(s), at azimuth %.4f delta; alpha %.9f degree, E %.9e" % (
              name, n5, s05, sk5, k5, wt.theta(p5) / D, al5, er5))
    if not (n5 == 1 and 0.0 < sk5 < 1.0 and 0.0 < s05 < 1.0 and abs(wt.theta(p5)) < 0.5 * D and
            k5 == {"a": 1, "b": 0}[name]):
        fails.append("F5 %s: the leg does not meet the wall %s the sector plane" % (name, {"a": "after",
                                                                                          "b": "before"}[name]))
    dd = wt.write_leg(os.path.join(OUT, "impact-" + name), "an exit through the outer wall on a turned step",
                      [(x5, v5, 1.0)], drag="NoDrag", deck=SWI, order=1)
    with open(os.path.join(dd, "input.ini"), "a") as fh:
        fh.write(ERO)
    rc, out, err, log = wt.leg(drv, dd, ["impact", 1, DT5, 1, "OUTPUT/end.bin"], "impact-" + name, threads=1,
                               fails=fails)
    if rc != 0:
        continue
    judge_impact("F5 " + name, log, vi5)
    try:
        ex5 = it.rows(os.path.join(dd, "OUTPUT", "outloc-A.bin"))
    except (OSError, ValueError, IndexError, KeyError) as exc:
        ex5 = []
        fails.append("F5 %s: OUTPUT/outloc-A.bin unreadable: %s" % (name, exc))
    if len(ex5) != 1 or ex5[0].get("bc") != 301:
        fails.append("F5 %s: %d exit record(s) %r, expected one through 301" % (name, len(ex5),
                                                                              [r.get("bc") for r in ex5]))
    else:
        r = ex5[0]
        dp = max(abs(r[k] - q) for k, q in zip(("X", "Y", "Z"), p5))
        da = abs(r["alpha"] - al5)
        du = abs(r["|u_p|"] - sp5)
        print("  F5 %s: the exit record: point %.1e m, alpha %.1e degree, |u_p| %.1e m/s from the closed form" % (
            name, dp, da, du))
        if not (dp <= TOL and da <= 1e-9 and du <= TOL * sp5):
            fails.append("F5 %s: the exit record (%r, %r, %r) alpha %r |u_p| %r, the closed form %r alpha %r |u_p| %r"
                         % (name, r["X"], r["Y"], r["Z"], r["alpha"], r["|u_p|"], p5, al5, sp5))
    path = os.path.join(dd, "OUTPUT", "wall.tec")
    try:
        zones = walltec.read(path)["zones"]
    except (OSError, ValueError, IndexError, KeyError) as exc:
        zones = []
        fails.append("F5 %s: %s unreadable: %s" % (name, path, exc))
    hits = [(z["title"], c, z["cells"]["g-A"][c], z["cells"]["g-ero"][c]) for z in zones
            for c in range(len(z["cells"].get("g-A", []))) if z["cells"]["g-A"][c] != 0.0]
    if len(hits) != 1:
        fails.append("F5 %s: wall.tec: %d wall cell(s) hit, expected 1: %r" % (name, len(hits), hits[:4]))
    else:
        ratio = hits[0][3] / hits[0][2]
        print("  F5 %s: wall.tec %s cell %d: g-ero / g-A %.12e, the Oka ratio %.12e (%.1e of it)" % (
            name, hits[0][0], hits[0][1], ratio, er5, abs(ratio - er5) / er5))
        if not abs(ratio - er5) <= TOL * er5:
            fails.append("F5 %s: wall.tec %s cell %d: g-ero / g-A %r, the Oka ratio at the impact %r" % (
                name, hits[0][0], hits[0][1], ratio, er5))

# F6: an exit through x = 0.1 after the facet's mirror and a turn inside the relocation
X6 = [0.0975, 0.0395, 0.0395 * math.tan(0.2 * D)]
E6 = [0.1003, YF + 3.5e-3, (YF + 3.5e-3) * math.tan(0.49 * D)]
V6 = [(E6[i] - X6[i]) / DT3 for i in range(3)]
_, xe6, _, _, _ = corner_end(1, X6, V6)
ve6 = [V6[i] + DT3 * (UG[i] - V6[i]) / TAU for i in range(3)]
sf6 = (YF - X6[1]) / (xe6[1] - X6[1])
a6 = [X6[i] + sf6 * (xe6[i] - X6[i]) for i in range(3)]
a6[1] -= 1.0e-12                                       # mirrorChord's set-back (bcBox minDist)
va6 = [V6[i] + sf6 * (ve6[i] - V6[i]) for i in range(3)]
va6[1] = -va6[1]
im6, vm6 = [xe6[0], 2.0 * YF - xe6[1], xe6[2]], [ve6[0], -ve6[1], ve6[2]]
tk6 = (TF * a6[1] - a6[2]) / ((im6[2] - a6[2]) - TF * (im6[1] - a6[1]))
tx6 = (0.1 - a6[0]) / (im6[0] - a6[0])
q6 = [a6[i] + tx6 * (im6[i] - a6[i]) for i in range(3)]
_, _, n6 = wt.fold(im6, [0.0, 0.0, 0.0])
p6 = wt.rot(q6, -n6 * D)
vi6 = wt.rot([va6[i] + tx6 * (vm6[i] - va6[i]) for i in range(3)], -n6 * D)
c6 = [im6[i] - a6[i] for i in range(3)]
al6 = math.degrees(math.acos(c6[0] / math.sqrt(sum(q * q for q in c6))))
sp6 = math.sqrt(sum(q * q for q in ve6))
print("  F6: the facet at %.4f of the chord, x = 0.1 at %.4f; the image at azimuth %.4f delta, from the facet the "
      "+delta/2 plane at %.4f, x = 0.1 at %.4f; the exit turned by %d sector(s) at azimuth %.4f delta, alpha %.9f "
      "degree" % (
          sf6, (0.1 - X6[0]) / (xe6[0] - X6[0]), wt.theta(im6) / D, tk6, tx6, n6, wt.theta(p6) / D, al6))
if not (sf6 < (0.1 - X6[0]) / (xe6[0] - X6[0]) and abs(wt.theta(xe6)) < 0.5 * D < wt.theta(im6) and
        0.0 < tk6 < tx6 < 1.0 and n6 == 1 and abs(wt.theta(p6)) < 0.5 * D):
    fails.append("F6: the leg does not turn the facet's image before its exit through x = 0.1")
dd = wt.write_leg(os.path.join(OUT, "outlet"), "an exit through x = 0.1 after a mirror and a turn", [(X6, V6, 1.0)],
                  deck=INP, order=1)
rc, out, err, log = wt.leg(drv, dd, ["impact", 1, DT3, 1, "OUTPUT/end.bin"], "outlet", threads=1, fails=fails)
if rc == 0:
    judge_impact("F6", log, vi6)
    try:
        ex6 = it.rows(os.path.join(dd, "OUTPUT", "outloc-A.bin"))
    except (OSError, ValueError, IndexError, KeyError) as exc:
        ex6 = []
        fails.append("F6: OUTPUT/outloc-A.bin unreadable: %s" % exc)
    if len(ex6) != 1 or ex6[0].get("bc") != 400:
        fails.append("F6: %d exit record(s) %r, expected one through 400" % (len(ex6), [r.get("bc") for r in ex6]))
    else:
        r = ex6[0]
        dp = max(abs(r[k] - q) for k, q in zip(("X", "Y", "Z"), p6))
        da = abs(r["alpha"] - al6)
        du = abs(r["|u_p|"] - sp6)
        print("  F6: the exit record: point %.1e m, alpha %.1e degree, |u_p| %.1e m/s from the closed form" % (
            dp, da, du))
        if not (dp <= TOL and da <= 1e-9 and du <= TOL * sp6):
            fails.append("F6: the exit record (%r, %r, %r) alpha %r |u_p| %r, the closed form %r alpha %r |u_p| %r" % (
                r["X"], r["Y"], r["Z"], r["alpha"], r["|u_p|"], p6, al6, sp6))

# F7: the relocation's turns: two in a row between the facet's mirror and x = 0's (a), three (b)
F7 = (("a", [0.002, 0.038999762398653826, 1.3613540519372556e-4], [-0.201, 2.29979, 0.0383267], 2),
      ("b", [0.002, 0.0389997624, 1.361354052e-4], [-0.201, 2.89976, 0.0433532], 3))
for name, x0, v0, nt in F7:
    _, xe, xf, vf, n = corner_end(1, x0, v0)
    im = [xe[0], 2.0 * YF - xe[1], xe[2]]
    print("  F7 %s: the end %.3f y_f past the facet, %.1e m past x = 0, at azimuth %.4f delta; its image at %.4f delta "
          "turned by %d sectors" % (name, (xe[1] - YF) / YF, -xe[0], wt.theta(xe) / D, wt.theta(im) / D, n))
    if not (xe[0] < 0.0 and abs(wt.theta(xe)) < 0.5 * D and n == nt):
        fails.append("F7 %s: the leg does not take %d turns between the two mirrors" % (name, nt))
    dd = wt.write_leg(os.path.join(OUT, "turns-" + name), "a relocation of %d turns" % nt, [(x0, v0, 1.0)], deck=INP,
                      order=1)
    rc, out, err, log = wt.leg(drv, dd, ["run", 1, DT3, 1, "OUTPUT/end.bin"], "turns-" + name, threads=1,
                               fails=fails)
    if rc == 0:
        judge_end("F7 " + name, log, xf, vf)


def exit_record(tag, dd, code, pt, al, sp):
    """The one exit record of dd through code: its point, alpha and |u_p| against the closed form."""
    try:
        ex = it.rows(os.path.join(dd, "OUTPUT", "outloc-A.bin"))
    except (OSError, ValueError, IndexError, KeyError) as exc:
        fails.append("%s: OUTPUT/outloc-A.bin unreadable: %s" % (tag, exc))
        return
    if len(ex) != 1 or ex[0].get("bc") != code:
        fails.append("%s: %d exit record(s) %r, expected one through %d" % (tag, len(ex), [r.get("bc") for r in ex],
                                                                           code))
        return
    r = ex[0]
    dp = max(abs(r[k] - q) for k, q in zip(("X", "Y", "Z"), pt))
    da, du = abs(r["alpha"] - al), abs(r["|u_p|"] - sp)
    print("  %s: the exit record: point %.1e m, alpha %.1e degree, |u_p| %.1e m/s from the closed form" % (tag, dp, da,
                                                                                                         du))
    if not (dp <= TOL and da <= 1e-9 and du <= TOL * sp):
        fails.append("%s: the exit record (%r, %r, %r) alpha %r |u_p| %r, the closed form %r alpha %r |u_p| %r" % (
            tag, r["X"], r["Y"], r["Z"], r["alpha"], r["|u_p|"], pt, al, sp))


def periodic_deck(dst, src=INP, nx=NX, outer="301", box=False):
    """dst/: the deck src with its x-min and x-max faces a 201 pair (each record's payload the partner cell and face)
    and the outer facet outer (None: kept); records `b i j k face code`, or `b face j k 1 code` (box); the other files
    linked to src's."""
    os.makedirs(dst, exist_ok=True)
    out, fc = [], 1 if box else 4
    for ln in open(os.path.join(src, "bc.txt")).read().split("\n"):
        w = ln.split()
        if len(w) == 6 and w[fc] in ("1", "2"):
            pi, pf = (str(nx), "2") if w[fc] == "1" else ("1", "1")
            out.append(ln[:-3] + "201")
            out.append(" ".join([w[0], pi, w[2], w[3], pf, "1", "0", "0", "1"]))
        elif len(w) == 6 and w[fc] == "4" and outer:
            out.append(ln[:-3] + outer)
        else:
            out.append(ln)
    open(os.path.join(dst, "bc.txt"), "w").write("\n".join(out))
    for f in sorted(os.listdir(src)):
        if f != "bc.txt" and not os.path.lexists(os.path.join(dst, f)):
            os.symlink(os.path.abspath(os.path.join(src, f)), os.path.join(dst, f))
    return dst


# F9: a step through the periodic x faces whose turned end then meets the outer wall (301): the chord crosses x = 0.1,
# goes on from x = 0, meets the wall in the sector its chord is in there
X9, V9 = [0.0995, 0.0392990423, 2.743635297e-4], [0.3, 0.15, 0.04]
xe9 = [X9[i] + DT3 * V9[i] for i in range(3)]
ve9 = [V9[i] + DT3 * (UG[i] - V9[i]) / TAU for i in range(3)]
_, _, n9 = wt.fold(xe9, ve9)
sx9 = (0.1 - X9[0]) / (xe9[0] - X9[0])
k9 = s9 = None
for k in range(0, n9 + 1):
    ck, sk = math.cos(k * D), math.sin(k * D)
    f0, f1 = X9[1] * ck + X9[2] * sk - YF, xe9[1] * ck + xe9[2] * sk - YF
    s = f0 / (f0 - f1) if f0 != f1 else -1.0
    q = wt.rot([X9[i] + s * (xe9[i] - X9[i]) for i in range(3)], -k * D)
    if 0.0 <= s <= 1.0 and abs(wt.theta(q)) <= 0.5 * D:
        k9, s9 = k, s
p9 = vi9 = None
if k9 is not None:
    p9 = wt.rot([X9[i] + s9 * (xe9[i] - X9[i]) - (0.1 if i == 0 else 0.0) for i in range(3)], -k9 * D)
    vi9 = wt.rot([V9[i] + s9 * (ve9[i] - V9[i]) for i in range(3)], -k9 * D)
    c9 = wt.rot([xe9[i] - X9[i] for i in range(3)], -k9 * D)
    al9 = math.degrees(math.acos(c9[1] / math.sqrt(sum(q * q for q in c9))))
    print("  F9: x = 0.1 at %.4f of the chord, the wall at %.4f in the frame of %d sector(s): (%.9f, %.10f, %.10e), "
          "alpha %.9f degree" % (sx9, s9, k9, p9[0], p9[1], p9[2], al9))
if k9 is None or not (n9 == 1 and k9 == 1 and 0.0 < sx9 < s9 < 1.0):
    fails.append("F9: the leg does not wrap through x = 0.1 before its turned end meets the wall in the next sector")
else:
    dd = wt.write_leg(os.path.join(OUT, "periodic-exit"), "a wall exit after a periodic wrap on a turned step",
                      [(X9, V9, 1.0)], deck=periodic_deck(os.path.join(OUT, "deck-P")), order=1)
    rc, out, err, log = wt.leg(drv, dd, ["impact", 1, DT3, 1, "OUTPUT/end.bin"], "periodic-exit", threads=1,
                               fails=fails)
    if rc == 0:
        judge_impact("F9", log, vi9)
        exit_record("F9", dd, 301, p9, al9, math.sqrt(sum(q * q for q in ve9)))

# L0, L1: a stage lookup that mirrors at a wall and turns at a k-face
R0L, R1L, NRL, DXL, NXL, LXL = 0.19, 0.99, 8, 0.1, 20, 2.0
DRL = (R1L - R0L) / NRL
YFL = R1L * math.cos(0.5 * D)
TL = math.tan(0.5 * D)
XL0, VL0, DTL = [0.97, 0.96, 5.026594e-3], [0.602, 0.799246, 0.071599], 0.05


W8 = wt.OM * (R0L + 7.5 * DRL) * math.cos(0.5 * D)     # gas order 1: row 8's cell value (make_wedge_case.py)


def stokes_l(x, v):
    """The Stokes rate at gas order 1: the cell's value (U0, 0, W8) turned to x's azimuth."""
    g = wt.rot([wt.U0, 0.0, W8], wt.theta(x))
    return [(g[i] - v[i]) / wt.TAU for i in range(3)]


def rate_l(x, v):
    """A stage state past the outer wall: the mirrored rate of its image (y -> 2 y_f - y)."""
    if x[1] <= YFL:
        return stokes_l(x, v)
    a = stokes_l([x[0], 2.0 * YFL - x[1], x[2]], [v[0], -v[1], v[2]])
    return [a[0], -a[1], a[2]]


x1 = [XL0[i] + DTL * VL0[i] for i in range(3)]
im1 = [x1[0], 2.0 * YFL - x1[1], x1[2]]
sl = (YFL - XL0[1]) / (x1[1] - XL0[1])
org = [XL0[i] + sl * (x1[i] - XL0[i]) for i in range(3)]
tk = (TL * org[1] - org[2]) / ((im1[2] - org[2]) - TL * (im1[1] - org[1]))
tf = (1.0 - org[0]) / (im1[0] - org[0])
ok0 = x1[1] > YFL and wt.theta(im1) > 0.5 * D and im1[0] > 1.0 and tk < tf < 1.0
print("  L0: stage 2's state %.3e m past the facet; its image at azimuth %.6f delta, %.1e m past x = 1; from the "
      "facet's crossing the +delta/2 plane at t %.6f, x = 1 at t %.6f" % (x1[1] - YFL, wt.theta(im1) / D, im1[0] - 1.0,
                                                                         tk, tf))
if not ok0:
    fails.append("L0: the leg does not meet the k-face after the wall's mirror (past the facet %.3e, azimuth %.6f "
                 "delta, t_k %.6f, t_x %.6f)" % (x1[1] - YFL, wt.theta(im1) / D, tk, tf))
deck = os.path.join(OUT, "deck-L")
os.makedirs(deck, exist_ok=True)
gen = subprocess.run([sys.executable, os.path.join(TOOLS, "make_wedge_case.py"), deck, "--nx", str(NXL), "--nr",
                      str(NRL), "--lx", str(LXL)], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                     universal_newlines=True)
if gen.returncode != 0:
    fails.append("L1: make_wedge_case.py exits %d: %s" % (gen.returncode, gen.stderr.strip()[-300:]))
nre = wt.retag(deck, 4, 301, 300) if gen.returncode == 0 else 0
for f, src in (("phase.txt", os.path.join(HERE, "..", "..", "common", "phase.txt")),
               ("properties.dat", os.path.join(HERE, "..", "..", "standard", "swirl-wedge", "INPUT",
                                               "properties.dat"))):
    if not os.path.lexists(os.path.join(deck, f)):
        os.symlink(os.path.abspath(src), os.path.join(deck, f))
if nre != NXL:
    fails.append("L1: %d outer-face records retagged 300, expected %d" % (nre, NXL))
dd = wt.write_leg(os.path.join(OUT, "lookup"), "a stage lookup past a wall, then a k-face (swirl deck, outer 300)",
                  [(XL0, VL0, 1.0)], deck=deck, order=1)
rc, out, err, log = wt.leg(drv, dd, ["run", 2, DTL, 1, "OUTPUT/end.bin"], "lookup", fails=fails)
if rc == 0:
    lg = wt.parse_log(log, "L1", fails)
    x, v = list(XL0), list(VL0)
    for c in wt.RKC[2]:
        a = rate_l(x, v)
        x, v = ([XL0[i] + c * (x[i] - XL0[i] + DTL * v[i]) for i in range(3)],
                [VL0[i] + c * (v[i] - VL0[i] + DTL * a[i]) for i in range(3)])
    xf, vf, n = wt.fold([x[0], 2.0 * YFL - x[1], x[2]], [v[0], -v[1], v[2]])
    if len(lg["PARCEL"]) != 1:
        fails.append("L1: %d PARCEL lines, expected 1" % len(lg["PARCEL"]))
    else:
        r = lg["PARCEL"][0]
        ex = max(abs(a - b) for a, b in zip(r["x"], xf))
        ev = max(abs(a - b) for a, b in zip(r["v"], vf))
        print("  L1: the end against the closed form x %.1e m, v %.1e m/s (its image turned by %d)" % (ex, ev, n))
        if not (ex <= TOL and ev <= TOL):
            fails.append("L1: the end state %r differs from the closed form %r by x %.3e m, v %.3e m/s" % (
                r["x"] + r["v"], xf + vf, ex, ev))


# FO: the chord followed through the faces in order (a step's relocation, a stage's lookup). The closed form marches
# the straight chord in the base sector's frame: at a sector plane the rest of the chord, both ends and both velocities,
# is turned back by the sector; at a 300 face the end and its velocity are mirrored, the chord goes on from the crossing
# set back 1e-12 m inside (mirrorChord); at an exit face the crossing, the velocity linear along the chord there and
# the angle of the chord from the face normal.
SD, CD = math.sin(0.5 * D), math.cos(0.5 * D)
KP, KM = (0.0, -SD, CD), (0.0, -SD, -CD)                # outward normals of the +delta/2 and -delta/2 planes


def dot3(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


class FDeck(object):
    """Column faces xs, row radii rs (the facet of row r at y = r cos(delta/2)), face codes, gas(row), drag time."""

    def __init__(self, path, xs, rs, codes, gas, tau):
        self.path, self.xs, self.rs, self.codes, self.gas, self.tau = path, xs, rs, codes, gas, tau
        self.ys = [r * CD for r in rs]

    def faces(self):
        return {1: ((-1.0, 0.0, 0.0), -self.xs[0]), 2: ((1.0, 0.0, 0.0), self.xs[-1]),
                3: ((0.0, -1.0, 0.0), -self.ys[0]), 4: ((0.0, 1.0, 0.0), self.ys[-1]), "k+": (KP, 0.0), "k-": (KM, 0.0)}

    def cell(self, x):
        i = max([k for k in range(len(self.xs) - 1) if k == 0 or x[0] >= self.xs[k]]) + 1
        j = max([k for k in range(len(self.ys) - 1) if k == 0 or x[1] >= self.ys[k]]) + 1
        return i, j


def march(dk, a, e, va, ve, maxm, four=False):
    """Face order from a (in the sector) to e: ('in', x, v, turns, ops) | ('exit', code, face, point, vimp, alpha,
    |v_e|, turns) | ('bound',). ops: the lookup's frame changes in order, ('T', angle) or ('M', n). four: a mirror past
    maxm gives ('lost', the image it takes) instead of ('bound',)."""
    a, e, va, ve = list(a), list(e), list(va), list(ve)
    last, nm, turns, ops = None, 0, 0, []
    for _ in range(10000):
        dd = [e[i] - a[i] for i in range(3)]
        best = None
        for f, (n, c) in dk.faces().items():
            r = dot3(n, dd)
            if r <= 0.0 or f == last:
                continue
            sf = (c - dot3(n, a)) / r
            if -1e-9 <= sf <= 1.0 and (best is None or sf < best[0]):
                best = (sf, f, n, c)
        if best is None:
            return ("in", e, ve, turns, ops)
        sf, f, n, c = best
        q = [a[i] + sf * dd[i] for i in range(3)]
        vq = [va[i] + sf * (ve[i] - va[i]) for i in range(3)]
        if f in ("k+", "k-"):
            t = -D if f == "k+" else D
            a, e, va, ve = wt.rot(q, t), wt.rot(e, t), wt.rot(vq, t), wt.rot(ve, t)
            last = "k-" if f == "k+" else "k+"
            turns += 1
            ops.append(("T", t))
            continue
        code = dk.codes[f]
        if code == 201:
            sh = (dk.xs[-1] - dk.xs[0]) * (1.0 if f == 1 else -1.0)
            a, e, va = [q[0] + sh, q[1], q[2]], [e[0] + sh, e[1], e[2]], vq
            last = 2 if f == 1 else 1
            continue
        if code == 300:
            nm += 1
            if nm > maxm:
                return ("lost", [e[i] - 2.0 * (dot3(n, e) - c) * n[i] for i in range(3)]) if four else ("bound",)
            e = [e[i] - 2.0 * (dot3(n, e) - c) * n[i] for i in range(3)]
            ve = [ve[i] - 2.0 * dot3(n, ve) * n[i] for i in range(3)]
            va = [vq[i] - 2.0 * dot3(n, vq) * n[i] for i in range(3)]
            a = [q[i] - 1.0e-12 * n[i] for i in range(3)]
            last = f
            ops.append(("M", n))
            continue
        alpha = math.degrees(math.acos(dot3(dd, n) / math.sqrt(dot3(dd, dd))))
        return ("exit", code, f, q, vq, alpha, math.sqrt(dot3(ve, ve)), turns)
    return ("bound",)


def fo_rate(dk, x0, x, v):
    """A stage state's rate: the lookup from x0 to x; the cell's gas turned to the found state's azimuth, the slip
    there, taken back through the frame changes in reverse order."""
    m = march(dk, x0, x, v, v, 2)
    if m[0] != "in":
        return None
    xl, vl, ops = m[1], m[2], m[4]
    if dk.tau is None:
        return [0.0, 0.0, 0.0]
    g = wt.rot(dk.gas(dk.cell(xl)[1]), wt.theta(xl))
    r = [(g[i] - vl[i]) / dk.tau for i in range(3)]
    for op, w in reversed(ops):
        r = wt.rot(r, -w) if op == "T" else [r[i] - 2.0 * dot3(w, r) * w[i] for i in range(3)]
    return r


def fo_step(dk, x0, v0, dt, p, four=False):
    """p stages from (x0, v0), each rate at the previous stage's state; the relocation of the last one."""
    x, v = list(x0), list(v0)
    for c in wt.RKC[p]:
        r = fo_rate(dk, x0, x, v)
        if r is None:
            return ("bound",)
        x, v = ([x0[i] + c * (x[i] - x0[i] + dt * v[i]) for i in range(3)],
                [v0[i] + c * (v[i] - v0[i] + dt * r[i]) for i in range(3)])
    return march(dk, x0, x, v0, v, 3, four)


R0L_, DRL_ = 0.19, 0.1
LDECK = os.path.join(OUT, "deck-L")
LMDECK = os.path.join(OUT, "deck-LM")
if os.path.isdir(LDECK) and not os.path.isdir(LMDECK):
    import shutil  # noqa: E402
    shutil.copytree(LDECK, LMDECK, symlinks=True)
    if wt.retag(LMDECK, 1, 400, 300) != NRL:
        fails.append("FO: the LM deck's face 1 not retagged 300 in %d records" % NRL)
DECKS = {
    "A": FDeck(INP, [0.005 * i for i in range(NX + 1)], [1e-8] + [0.005 * k for k in range(1, 9)],
               {1: 300, 2: 400, 3: 300, 4: 300}, lambda j: list(UG), TAU),
    "S": FDeck(SWI, [0.01 * i for i in range(201)], [0.19 + 0.02 * k for k in range(41)],
               {1: 400, 2: 400, 3: 301, 4: 301}, None, None),
    "L": FDeck(LDECK, [0.1 * i for i in range(NXL + 1)], [R0L_ + DRL_ * k for k in range(NRL + 1)],
               {1: 400, 2: 400, 3: 301, 4: 300}, lambda j: [wt.U0, 0.0, wt.OM * (R0L_ + (j - 0.5) * DRL_) * CD],
               wt.TAU),
}
DECKS["LM"] = FDeck(LMDECK, DECKS["L"].xs, DECKS["L"].rs, {1: 300, 2: 400, 3: 301, 4: 300}, DECKS["L"].gas, wt.TAU)
DECKS["AP"] = FDeck(periodic_deck(os.path.join(OUT, "deck-P")), DECKS["A"].xs, DECKS["A"].rs,
                    {1: 201, 2: 201, 3: 300, 4: 301}, DECKS["A"].gas, TAU)
LPDECK = os.path.join(OUT, "deck-LP")
if os.path.isdir(LDECK) and not os.path.isdir(LPDECK):
    periodic_deck(LPDECK, src=LDECK, nx=NXL, outer=None, box=True)
DECKS["LP"] = FDeck(LPDECK, DECKS["L"].xs, DECKS["L"].rs, {1: 201, 2: 201, 3: 301, 4: 300}, DECKS["L"].gas, wt.TAU)
L2DECK = os.path.join(OUT, "deck-L2")
if os.path.isdir(LDECK) and not os.path.isdir(L2DECK):
    os.makedirs(L2DECK)
    gen2 = subprocess.run([sys.executable, os.path.join(TOOLS, "make_wedge_case.py"), L2DECK, "--nx", str(NXL), "--nr",
                           str(NRL), "--lx", str(LXL), "--blocks", "2"], stdout=subprocess.DEVNULL,
                          stderr=subprocess.PIPE, universal_newlines=True)
    if gen2.returncode != 0:
        fails.append("FO: make_wedge_case.py --blocks 2 exits %d: %s" % (gen2.returncode, gen2.stderr.strip()[-300:]))
    elif wt.retag(L2DECK, 4, 301, 300) != NXL:
        fails.append("FO: the L2 deck's outer face not retagged 300 in %d records" % NXL)
    for f in ("phase.txt", "properties.dat"):
        if not os.path.lexists(os.path.join(L2DECK, f)):
            os.symlink(os.path.abspath(os.path.join(LDECK, f)), os.path.join(L2DECK, f))
DECKS["L2"] = FDeck(L2DECK, DECKS["L"].xs, DECKS["L"].rs, {1: 400, 2: 400, 3: 301, 4: 300}, DECKS["L"].gas, wt.TAU)
# (name, deck, stages, dt, N, start x, start v): A the deck above (its axis row's face 3 a 200 that reflects), S the
# F5 deck without drag, L the L1 deck, LM L with face 1 a 300 too, AP and LP A and L with their x faces a 201 pair (AP's
# outer facet 301), L2 L as two blocks joined by a 101 face at x = 1; N 0.001 on A and AP keeps the offered step
# above dt
FO = (
    ("F8", "A", 1, 0.01, 1.0, [0.0975, 0.039499458543773354, 2.0682057134107339e-4], [0.28, 0.35, 0.06]),
    ("a1", "A", 1, 0.01, 1e-3, [0.03671224, 0.03946591, -5.74634e-05], [0.226593, 0.669746, 0.0649696]),
    ("a2", "L", 1, 0.05, 1.0, [0.3163779, 0.9755715, -0.001420519], [0.915272, 1.97735, 0.339939]),
    ("b1", "A", 1, 0.01, 1e-3, [0.07535507, 0.03469008, -1.169942e-05], [0.16759, 0.575718, 0.0769961]),
    ("b2", "A", 1, 0.01, 1e-3, [0.07319503, 0.03873962, -1.737696e-06], [0.467616, 0.249452, 0.13614]),
    ("b3", "L", 1, 0.05, 1.0, [1.427628, 0.9420968, 0.001122622], [0.826121, 1.85417, 0.682863]),
    ("c1", "A", 1, 0.01, 1e-3, [0.06210131, 0.03943429, 5.27331e-05], [0.234486, 0.693298, -0.0641995]),
    ("c2", "A", 1, 0.01, 1e-3, [0.02367518, 0.03555757, -5.212134e-05], [0.477125, 0.474542, -0.070644]),
    ("c3", "A", 1, 0.01, 1e-3, [0.05386057, 0.03676348, 1.288911e-06], [0.160991, 0.650887, -0.14259]),
    ("c4", "L", 1, 0.05, 1.0, [0.9413832, 0.9526024, -0.0006988108], [0.667481, 1.45996, -0.685662]),
    ("d1", "A", 1, 0.01, 1e-3, [0.03242514, 0.002963721, -1.996431e-07], [0.144975, 0.0940388, 0.119934]),
    ("d3", "A", 1, 0.01, 1e-3, [0.0431719, 0.002909636, 1.497574e-08], [0.201367, 4.32723, 1.88532]),
    ("d4", "A", 1, 0.01, 1e-3, [0.04757736, 0.01932254, -8.06657e-06], [0.279133, 5.59438, 5.87538]),
    ("d5", "A", 1, 0.01, 1e-3, [0.02313367, 0.01857356, 4.769701e-07], [-0.392302, 6.75975, -5.46038]),
    ("d6", "A", 1, 0.01, 1e-3, [0.0525, 0.003999916596, 2.58306934e-05], [0.3, -0.7999914423, -0.002166149677]),
    ("e1", "A", 1, 0.01, 1e-3, [0.005628827, 0.0390226, -6.155289e-05], [-0.585046, 0.452601, 0.0786775]),
    ("e2", "A", 1, 0.01, 1e-3, [0.0007211064, 0.03770129, -9.370438e-05], [-1.39589, 0.43451, 0.148385]),
    ("e3", "A", 1, 0.01, 1e-3, [0.003695289, 0.03803033, -1.615921e-06], [-0.420444, 0.999011, -0.0586147]),
    ("e4", "A", 1, 0.01, 1e-3, [0.01091162, 0.03806375, -2.504579e-05], [-1.24865, 0.506294, -0.147857]),
    ("fa2", "L", 2, 0.05, 1.0, [0.4394857, 0.9750445, -0.001359427], [0.357515, 1.84476, 0.322621]),
    ("fb2", "L", 2, 0.05, 1.0, [1.029684, 0.9645142, -0.0007095085], [0.406927, 1.00923, 0.71424]),
    ("fb12", "L", 2, 0.05, 1.0, [1.415105, 0.9465289, 0.00132192], [0.206038, 1.05897, 0.345277]),
    ("fc2", "L", 2, 0.05, 1.0, [0.4359598, 0.9798264, -2.693022e-05], [0.990794, 1.92477, -0.3211]),
    ("fdw2", "A", 2, 0.01, 1e-3, [0.05855148, 0.01966163, 1.129344e-05], [0.0972193, 7.46172, 5.38106]),
    ("fe2", "LM", 2, 0.05, 1.0, [0.1712729, 0.9807381, -0.002786083], [-3.8338, 1.92623, 0.40593]),
    ("fa3", "L", 3, 0.05, 1.0, [0.7748784, 0.9838821, 0.002026484], [0.21202, 0.990044, 0.39048]),
    ("fb3", "L", 3, 0.05, 1.0, [0.9400307, 0.9505956, -0.0001606801], [0.857434, 1.87263, 0.712564]),
    ("fdw3", "A", 3, 0.01, 1e-3, [0.03517823, 0.01928253, 4.370786e-07], [0.237261, 7.2585, 4.88157]),
    ("fe3", "LM", 3, 0.05, 1.0, [0.07903162, 0.9799115, 0.005517888], [-3.67709, 2.34771, 0.209564]),
    ("fem3", "LM", 3, 0.05, 1.0, [0.03365451, 0.9825881, -0.004678409], [-1.46006, 1.8589, -0.344622]),
    ("g1", "S", 1, 0.05, 1.0, [0.8549515, 0.938361, -0.0004850275], [-0.250944, 1.31455, 0.850104]),
    ("g3", "A", 1, 0.01, 1e-3, [0.09740939, 0.03957602, -2.323257e-05], [0.547595, 1.28613, 0.26048]),
    ("g4", "A", 1, 0.01, 1e-3, [0.09621716, 0.03839827, 3.686605e-05], [0.424347, 0.357279, 0.149202]),
    ("g5", "A", 1, 0.01, 1e-3, [0.09659345, 0.03915581, 4.118191e-05], [0.445358, 0.200256, -0.183083]),
    ("g6", "S", 1, 0.05, 1.0, [1.975448, 0.6174622, -0.0005496472], [1.19176, -0.00503502, 1.10832]),
    ("w1", "AP", 1, 0.01, 1e-3, [0.09908612883297832, 0.038933000917444165, 8.757262420382423e-05],
     [1.4165189227749408, 0.10178556815848738, -0.3121648395084408]),
    ("fm2", "LM", 2, 0.05, 1.0, [0.010192771984192462, 0.9830649017424478, 0.0009964701289310925],
     [-3.258740563470764, 0.3973746844224852, -2.143172531226893]),
    ("fw2", "LP", 2, 0.05, 1.0, [1.9866014030198988, 0.5793577364439715, -0.004286380276649806],
     [1.4734618297053863, 0.1202701475251868, 0.6698089469797166]),
    ("m3", "L", 1, 0.05, 1.0, [1.3406204237422725, 0.9899623038335295, -0.0005023780013522826],
     [0.5075482442541395, 0.08727511480710173, 3.709649956736938]),
    ("n1", "L2", 1, 0.05, 1.0, [0.9920635896984242, 0.9762390245966219, -0.0028462696635187562],
     [2.294785009381998, 0.23624387917366807, 2.342354677820003]),
    ("fn2", "L2", 2, 0.05, 1.0, [0.9734619076949593, 0.6071377351003315, -0.003007386492904256],
     [1.689465308779929, -0.12176296313123446, 0.9551018939367882]),
    ("edge1", "L", 1, 0.05, 1.0, [1.9, 0.7410680725304947, -0.006467203092926073],
     [2.996997942666571, 1.3144913790546608, -3.1781673480053763]),
)
nfo = 0
for name, dname, p, dtf, nf, x0, v0 in FO:
    dk = DECKS[dname]
    if not os.path.isdir(dk.path):
        fails.append("FO %s: deck %s missing" % (name, dname))
        continue
    res = fo_step(dk, x0, v0, dtf, p)
    tag = "fo-" + name
    if res[0] == "bound":
        fails.append("FO %s: the closed form meets a bound" % name)
        continue
    mode = "impact" if res[0] == "exit" else "run"
    dd = wt.write_leg(os.path.join(OUT, tag), "face order, leg %s" % name, [(x0, v0, nf)], deck=dk.path, order=1,
                      drag="NoDrag" if dk.tau is None else "Stokes")
    rc, out, err, log = wt.leg(drv, dd, [mode, p, dtf, 1, "OUTPUT/end.bin"], tag, threads=1, fails=fails)
    if rc != 0:
        continue
    nfo += 1
    if res[0] == "in":
        i, j = dk.cell(res[1])
        print("  FO %s (deck %s, %d stage(s)): kept, %d sector plane(s) crossed, cell (%d, %d)" % (name, dname, p,
                                                                                                res[3], i, j))
        judge_end("FO " + name, log, res[1], res[2])
        continue
    _, code, f, q, vq, al, sp, nt = res
    i, j = dk.cell(q)
    want = (1, f, j if f in (1, 2) else i, 1)
    print("  FO %s (deck %s): exit %d through face %d after %d sector plane(s), cell %r, alpha %.9f degree" % (
        name, dname, code, f, nt, want, al))
    imp = impacts(log)
    if len(imp) == 1 and tuple(imp[0][1]) != want:
        fails.append("FO %s: the impact booked in cell %r, the chord meets the face in %r" % (name, imp[0][1], want))
    judge_impact("FO " + name, log, vq)
    exit_record("FO " + name, dd, code, q, al, sp)
print("  FO: %d of %d legs ran" % (nfo, len(FO)))

# X3: three mirrors at the facet with sector planes between, then the face the walk meets; deck L, one stage, dt 0.05;
# LX: L with x = 2 a wall 301 too. E5 an exit through x = 2 (a: inside the step; E5 itself: a start on the facet; b: a
# start on a sector plane; c: the crossing on the line between rows 7 and 8; d: on a sector plane, compared in the
# frame of the copy recorded); E6 a wall (a: x = 2; b: the inner wall 301; c: x = 2 between two rows); E7 a fourth
# mirror (c: an exit after it); K3w kept after three
LXDECK = os.path.join(OUT, "deck-LX")
if os.path.isdir(LDECK) and not os.path.isdir(LXDECK):
    shutil.copytree(LDECK, LXDECK, symlinks=True)
    os.remove(os.path.join(LXDECK, "bc.txt"))
    shutil.copy(os.path.join(LDECK, "bc.txt"), os.path.join(LXDECK, "bc.txt"))
    if wt.retag(LXDECK, 2, 400, 301) != NRL:
        fails.append("X3: the LX deck's face 2 not retagged 301 in %d records" % NRL)
DECKS["LX"] = FDeck(LXDECK, DECKS["L"].xs, DECKS["L"].rs, {1: 400, 2: 301, 3: 301, 4: 300}, DECKS["L"].gas, wt.TAU)
X3 = (
    ("E5", "L", "exit", [1.9758914583979283, 0.9899623038335295, -0.0005023780013522826],
     [0.5075482442541395, 0.08727511480710173, 3.709649956736938]),
    ("E5a", "L", "exit", [1.922695, 0.9875, 0.0029], [1.65, -0.16, 7.27]),
    ("E5b", "L", "exit", [1.923736, 0.9875623952181756, 0.008618326458194098], [1.65, -0.16, 7.27]),
    ("E5c", "L", "exit", [1.924617894566062, 0.9332, -0.005], [1.64, 16.53, -46.55]),
    ("E5d", "L", "exit", [1.924256738646013, 0.9875, 0.0029], [1.65, -0.16, 7.27]),
    ("E6a", "LX", "exit", [1.922695, 0.9875, 0.0029], [1.65, -0.16, 7.27]),
    ("E6b", "L", "exit", [0.7043, 0.9335, 0.00197], [1.73, 110.34, 25.823]),
    ("E6c", "LX", "exit", [1.924617894566062, 0.9332, -0.005], [1.64, 16.53, -46.55]),
    ("E7a", "L", "lost", [0.857, 0.9875, 0.0029], [1.65, -0.16, 12.5]),
    ("E7b", "L", "lost", [0.82, 0.9401, 0.0027], [0.573, 20.71, 55.44]),
    ("E7c", "L", "lost", [1.91932, 0.9875, 0.0029], [1.65, -0.16, 12.5]),
    ("K3w", "L", "in", [0.857, 0.9875, 0.0029], [1.65, -0.16, 7.27]),
)


def x3_cells(dk, f, q):
    """The face cells (1, f, m, 1) that hold the face point q (base sector frame): two on the line between two."""
    edges = dk.ys if f in (1, 2) else dk.xs
    u = q[1] if f in (1, 2) else q[0]
    m = max([k for k in range(len(edges) - 1) if k == 0 or u >= edges[k]]) + 1
    ms = {m}
    for k in (m - 1, m):
        if 0 < k < len(edges) - 1 and abs(u - edges[k]) <= 1.0e-12:
            ms |= {k, k + 1}
    return [(1, f, mm, 1) for mm in sorted(ms)]


def x3_area(dk, f, m):
    """The area of face cell m of face f: x faces a trapezoid between two rows, the facets a rectangle."""
    if f in (1, 2):
        return (dk.rs[m] ** 2 - dk.rs[m - 1] ** 2) * math.sin(D) / 2.0
    return (dk.xs[m] - dk.xs[m - 1]) * 2.0 * (dk.rs[0] if f == 3 else dk.rs[-1]) * SD


def centroids(z):
    """Per cell of a wall zone (i fastest) the mean of its corner nodes."""
    I, J, K = z["I"], z["J"], z["K"]
    out = []
    for k in range(max(K - 1, 1)):
        for j in range(max(J - 1, 1)):
            for i in range(max(I - 1, 1)):
                ns = [(i + a) + I * ((j + b) + J * (k + c)) for a in ((0, 1) if I > 1 else (0,))
                      for b in ((0, 1) if J > 1 else (0,)) for c in ((0, 1) if K > 1 else (0,))]
                out.append([sum(z["nodes"][w][n] for n in ns) / len(ns) for w in ("x", "y", "z")])
    return out


MP = math.pi / 6.0 * wt.RHO_P * wt.D_P ** 3
for name, dname, want, x0, v0 in X3:
    dk = DECKS[dname]
    res = fo_step(dk, x0, v0, 0.05, 1, four=True)
    if res[0] != want:
        fails.append("X3 %s: the closed form gives %r, the leg was designed for %s" % (name, res[:2], want))
        continue
    tag = "x3-" + name
    dd = wt.write_leg(os.path.join(OUT, tag), "after three mirrors, leg %s" % name, [(x0, v0, 1.0)], deck=dk.path,
                      order=1)
    if dname == "LX" or name == "E6b":
        with open(os.path.join(dd, "input.ini"), "a") as fh:
            fh.write(ERO)
    rc, out, err, log = wt.leg(drv, dd, ["impact", 1, 0.05, 1, "OUTPUT/end.bin"], tag, threads=1, fails=fails)
    if rc != 0:
        continue
    ws = [ln.split() for ln in out.splitlines() if "parcel(s) whose end position no cell holds" in ln]
    lost = 0 if not ws else (int(ws[0][3]) if len(ws) == 1 and ws[0][:3] == ["[WARNING]", "step", "1:"] else -1)
    try:
        ex = it.rows(os.path.join(dd, "OUTPUT", "outloc-A.bin"))
    except (OSError, ValueError, IndexError, KeyError) as exc:
        fails.append("X3 %s: OUTPUT/outloc-A.bin unreadable: %s" % (name, exc))
        continue
    imp = impacts(log)
    npar = len([ln for ln in log if ln.startswith("PARCEL")])
    if want == "lost":
        dx = max(abs(ex[0][k] - q) for k, q in zip(("X", "Y", "Z"), res[1])) if len(ex) == 1 else float("inf")
        print("  X3 %s: lost at a fourth mirror, warning count %d, %d exit record(s) %r, the image %.1e m off" % (
            name, lost, len(ex), [r.get("bc") for r in ex], dx))
        if lost != 1:
            fails.append("X3 %s: the loss count %d, expected 1" % (name, lost))
        if len(ex) != 1 or ex[0].get("bc") != 0 or imp or npar:
            fails.append("X3 %s: %d exit record(s) %r, %d IMPACT and %d PARCEL line(s), expected one record bc 0" % (
                name, len(ex), [r.get("bc") for r in ex], len(imp), npar))
        elif not dx <= TOL:
            fails.append("X3 %s: the record at %r, the image after the fourth mirror %r (%.3e m)" % (
                name, [ex[0][k] for k in ("X", "Y", "Z")], res[1], dx))
        continue
    if lost != 0:
        fails.append("X3 %s: the loss count %d, expected 0" % (name, lost))
    if want == "in":
        print("  X3 %s: kept after three mirrors, %d sector plane(s) crossed" % (name, res[3]))
        judge_end("X3 " + name, log, res[1], res[2])
        continue
    _, code, f, q, vq, al, sp, nt = res
    cand = x3_cells(dk, f, q)
    vm = math.sqrt(dot3(vq, vq))
    if name == "E5d" and len(ex) == 1 and (ex[0]["Z"] < 0.0) != (q[2] < 0.0):
        tq = D if q[2] < 0.0 else -D                   # on a sector plane: the other sector's copy
        q, vq = wt.rot(q, tq), wt.rot(vq, tq)
    if len(ex) != 1 or ex[0].get("bc") != code:
        fails.append("X3 %s: %d exit record(s) %r, expected one through %d" % (name, len(ex), [r.get("bc") for r in ex],
                                                                            code))
    cell = tuple(imp[0][1]) if len(imp) == 1 else None
    if len(ex) == 1:
        r = ex[0]
        afr = [x3_area(dk, f, c[2]) for c in cand]
        af = afr[cand.index(cell)] if cell in cand else min(afr, key=lambda a: abs(r["Af"] - a))
        dx = max(abs(r[k] - c) for k, c in zip(("X", "Y", "Z"), q))
        da, dA, du = abs(r["alpha"] - al), min(abs(r["Af"] - a) / a for a in afr), abs(r["|u_p|"] - sp) / sp
        print("  X3 %s (deck %s): the record bc %d after %d sector plane(s), point %.1e m, alpha %.9f (%.1e degree), "
              "Af %.1e, |u_p| %.1e off the closed form" % (name, dname, r["bc"], nt, dx, r["alpha"], da, dA, du))
        if not dx <= TOL:
            fails.append("X3 %s: the exit point %r, the closed form %r (%.3e m)" % (
                name, [r[k] for k in ("X", "Y", "Z")], q, dx))
        if not da <= 1e-9:
            fails.append("X3 %s: alpha %r, the closed form %r degree" % (name, r["alpha"], al))
        if not abs(r["Af"] - af) <= TOL * af:
            fails.append("X3 %s: Af %r, the closed form %r (the cell booked %r)" % (name, r["Af"], af, cell))
        if not du <= TOL:
            fails.append("X3 %s: |u_p| %r, the closed form %r" % (name, r["|u_p|"], sp))
    if len(imp) != 1 or imp[0][0] != code or cell not in cand:
        fails.append("X3 %s: IMPACT line(s) %r, expected one through %d in %r" % (name, [w[:2] for w in imp], code,
                                                                                cand))
    if len(imp) == 1:
        dv = max(abs(a - b) for a, b in zip(imp[0][3], vq)) / vm
        print("  X3 %s: IMPACT %d cell %r, its velocity %.1e of |v| off the closed form" % (name, imp[0][0], cell, dv))
        if not dv <= TOL:
            fails.append("X3 %s: the impact velocity %r, the closed form %r" % (name, imp[0][3], vq))
    if code != 301:
        continue
    nrm = dk.faces()[f][0]
    E = ta.erosion_ratio("Oka", vm, math.asin(min(1.0, abs(dot3(vq, nrm)) / vm)), wt.D_P, OKA, None, 1800.0)
    try:
        zones = walltec.read(os.path.join(dd, "OUTPUT", "wall.tec"))["zones"]
    except (OSError, ValueError, IndexError, KeyError) as exc:
        fails.append("X3 %s: wall.tec unreadable: %s" % (name, exc))
        continue
    hits = []
    for z in zones:
        for c, ctr in enumerate(centroids(z)):
            if z["cells"]["g-A"][c] != 0.0 or z["cells"]["g-ero"][c] != 0.0:
                fz = int(z["title"].split("F")[1])
                hits.append((x3_cells(dk, fz, ctr)[0], z["cells"]["g-A"][c], z["cells"]["g-ero"][c]))
    book = cell if cell in cand else (hits[0][0] if len(hits) == 1 and hits[0][0] in cand else cand[0])
    ab = x3_area(dk, f, book[2])
    gA, gE = MP / (ab * 0.05), MP * E / (ab * 0.05)
    if len(hits) != 1 or hits[0][0] != book:
        fails.append("X3 %s: wall.tec cells hit %r, expected %r alone (g-A %r, g-ero %r)" % (
            name, [h[0] for h in hits], book, gA, gE))
        continue
    eA, eE = abs(hits[0][1] - gA) / gA, abs(hits[0][2] - gE) / gE
    print("  X3 %s: wall.tec cell %r: g-A %.1e and g-ero %.1e off M and M E (E %.12e)" % (name, book, eA, eE, E))
    if not eA <= TOL:
        fails.append("X3 %s: wall.tec cell %r g-A %r, expected %r" % (name, book, hits[0][1], gA))
    if not eE <= TOL:
        fails.append("X3 %s: wall.tec cell %r g-ero %r, expected %r" % (name, book, hits[0][2], gE))
print("  X3: %d legs" % len(X3))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-wedge-wall: mirrors at walls off the axis plane, the end turned into the sector, a corner "
      "past two walls and a k-face at 1 to 3 stages, chords over two cells, exits after a sector turn, restarts, "
      "a stage lookup that mirrors and turns")

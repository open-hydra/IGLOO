#!/usr/bin/env python3
"""step-inj-restart: N steps with injection, the population written (version 4), read back and N more steps = 2N steps
in one go, byte for byte: the population file, the exit record and the release record.

Deck J (tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1), NoDrag, NoHeat, N = 3, dt = 1e-4, binary
particle files, one thread (step-inj-train B's timeline: releases every 10 steps from step 11, exits from step 160).
  R   (1) `run 3 1e-4 400 OUTPUT/full.bin`; (2) `run 3 1e-4 200 OUTPUT/half.bin`, a new run; (3) `run 3 1e-4 200
      OUTPUT/cont.bin OUTPUT/half.bin` in (2)'s directory, a continuation (its records appended)
  R1  full.bin == cont.bin, outloc-A.bin and injection-A.bin of (3) == (1)'s, byte for byte
  R2  half.bin and full.bin are version 4; full.bin's sites: 39 releases each, last release at 0.039 s, pending 10 dt
      rate, released mass 156 x 10 dt rate (1e-12); each live slot's birth record = its release's site
      (block 1, i 1, j m, k n; face 1)
  W   the same with the outlet face coded 301 and [IGLOO-Erosion] model = none, wall-density = 1800: R1 on the three
      files, and half.bin is version 4 with its wall window (decode_pop: the window after the injection section)
  O   R at gas order 2 (the parcels' dual cells located at each offer, not stored in the file): R1 and R2
  M   R on step-inj-train M2's two materials (A, family 1; B, family 2: field 1 0.3469, Rosin-Rammler, density
      1000): R1 on the population file and both materials' exit and release records; R2 per material (sites 39
      releases each, pending 10 dt rate_m); full.bin's injection section in material order, each material's
      released mass, momentum and energy = its injected_totals at the end of the one-go run (INJM, 1e-15)
  S   the own-born deck of step-inj-ownborn H3 (402 cell (1, 1), gas at rest, Stokes, N = 1, pop.txt): `run 3 1e-4 80`
      in one go against `run 3 1e-4 30 OUTPUT/half.bin`, then `run 3 1e-4 50 OUTPUT/cont.bin OUTPUT/half.bin`: R1 on
      the population file and the release record, the release IDs 2 and 3 (steps 20 and 39): the parcel of step 20,
      still in its injection cell at the split, counts after the read (its birth record kept)
  W3  IGLOO 2.3.0's own version-3 file with the wall window (fixtures/w-half-2.3.0.bin: leg W's half.bin as 2.3.0
      wrote it) read by deck W, 0 steps, x.bin written: version 4; group 1's last ID given and ID base 76, its live
      slots the file's (56, the largest ID 76, as 2.3.0's own log lists them: cell, position, velocity, size and
      stream exactly), its sites' counts 19 and last release 0.019 s, their pending mass and the released totals (mass,
      momentum, energy) the file's exactly; the wall window the file's exactly, its arrived
      mass summed over the outlet face 7.7272727272727286e-05
Usage: check.py <stepdrive>"""
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import inj_tools as it  # noqa: E402
import step_tools as st  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
BOX = ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1]
RATE = it.rate_401(2, 2)
ERO = "[IGLOO-Erosion]\nmodel        = none\nwall-density = 1800.0\n"
deckM, KR = it.two_material_deck(os.path.join(OUT, "deck-m"), BOX)
LEGS = (("r", BOX, "", 1, "NoDrag", ["A"]), ("w", BOX + ["--outlet-code", 301], ERO, 1, "NoDrag", ["A"]),
        ("o", BOX, "", 2, "NoDrag", ["A"]), ("m", None, it.GPB2, 1, "NoDrag", ["A", "B"]))
for tag, args, extra, order2, drag, mnames in LEGS:
    deck = deckM if args is None else it.make_deck(os.path.join(OUT, "deck-" + tag), args)
    rates = [it.rate_401(2, 2, krho=k) for k in KR] if args is None else [RATE]
    one = it.write_case(os.path.join(OUT, tag + "-full"), deck, "restart " + tag, extra=extra, order=order2, drag=drag)
    two = it.write_case(os.path.join(OUT, tag + "-half"), deck, "restart " + tag, extra=extra, order=order2, drag=drag)
    r1, o1, e1, log1 = it.leg(drv, one, ["run", 3, 1e-4, 400, "OUTPUT/full.bin"], "full", threads=1, fails=fails)
    r2 = it.leg(drv, two, ["run", 3, 1e-4, 200, "OUTPUT/half.bin"], "half", threads=1, fails=fails)[0]
    if r2 == 0:
        shutil.copy(os.path.join(two, "OUTPUT", "half.bin"), os.path.join(two, "OUTPUT", "half-kept.bin"))
    r3 = it.leg(drv, two, ["run", 3, 1e-4, 200, "OUTPUT/cont.bin", "OUTPUT/half.bin"], "cont", threads=1,
                fails=fails)[0] if r2 == 0 else 1
    if r1 or r2 or r3:
        continue
    pairs = [("full.bin", "cont.bin")] + [(f % m, f % m) for m in mnames for f in ("outloc-%s.bin", "injection-%s.bin")]
    for a, b in pairs:
        r = it.same_bytes(os.path.join(one, "OUTPUT", a), os.path.join(two, "OUTPUT", b), "R1 " + tag, fails)
        if r is not None:
            print("  %s: %s %d bytes, %s %d bytes, %s" % (tag, a, r[0], b, r[1], "the same" if r[2] else "DIFFERENT"))
    full, kept = os.path.join(one, "OUTPUT", "full.bin"), os.path.join(two, "OUTPUT", "half-kept.bin")
    if not (os.path.isfile(full) and os.path.isfile(kept)):
        fails.append("R2 %s: full.bin %s, half-kept.bin %s" % (tag, os.path.isfile(full), os.path.isfile(kept)))
        continue
    ver, t, mats, win, inj = st.decode_pop(full, sites=True)
    hv, _, _, hwin, hinj = st.decode_pop(kept, sites=True)
    if ver != 4 or hv != 4 or inj is None or len(inj) != len(mnames):
        fails.append("R2 %s: versions %d, %d (expected 4), %s material sections" %
                     (tag, ver, hv, None if inj is None else len(inj)))
        continue
    order = it.site_order(2, 2)
    end = it.injm(log1)
    for m, (name, rate) in enumerate(zip(mnames, rates)):
        ss = inj[m]["groups"][0]
        if ([s["key"] for s in ss] != [[1, 1, a, b] for a, b in order] or any(s["nReleased"] != 39 for s in ss) or
                any(it.rel(s["tLast"], 0.039) > 1e-12 or it.rel(s["pending"], 10 * 1e-4 * rate) > 1e-12 for s in ss)):
            fails.append("R2 %s %s: sites %r" % (tag, name, ss))
        if it.rel(inj[m]["mass"], 156 * 10 * 1e-4 * rate) > 1e-12:
            fails.append("R2 %s %s: released mass %.16e, expected %.16e" % (tag, name, inj[m]["mass"],
                                                                           156 * 10 * 1e-4 * rate))
        if len(mnames) > 1:
            q = end.get((400, m + 1))
            got = [inj[m]["mass"]] + list(inj[m]["momentum"]) + [inj[m]["energy"]]
            if q is None or any(it.rel(a, b) > 1e-15 for a, b in zip(got, q[:5]) if b != 0.0):
                fails.append("M %s: full.bin's section %d %r, injected_totals at the end %r" % (name, m + 1, got, q))
            else:
                print("  m: full.bin's section %d (%s): released %.16e kg = INJM" % (m + 1, name, got[0]))
        live = [sl for sl in mats[m][1][0][1] if sl["time"] >= 0.0]
        if not live or any(sl["fInj"] != 1 or sl["iInj"][:2] != [1, 1] or
                           (sl["iInj"][2], sl["iInj"][3]) not in order for sl in live):
            births = [(sl["iInj"], sl["fInj"]) for sl in live][:4]
            fails.append("R2 %s %s: birth records of the live slots %r" % (tag, name, births))
    if tag == "w" and hwin is None:
        fails.append("W: half.bin holds no wall window after its injection section")

# S: the own-born count across the read (the birth records of the population file)
POP = "material x y z u v w T d N\nA 0.02 0.01 0.015 0.0 0.0 0.0 600.0 1.189e-5 100.0\n"
deck = it.make_deck(os.path.join(OUT, "deck-s"), ["--nx", 4, "--ny", 2, "--nz", 2, "--ug", 0, "--kv", 1, "--kt", 1])
it.rewrite_inlets(deck, it.to402)
dirs = []
for name in ("s-full", "s-half"):
    dd = it.write_case(os.path.join(OUT, name), deck, "restart, own-born", drag="Stokes", bc="parcels-per-cell = 1",
                       pop="population = pop.txt")
    open(os.path.join(dd, "pop.txt"), "w").write(POP)
    dirs.append(dd)
one, two = dirs
r1 = it.leg(drv, one, ["run", 3, 1e-4, 80, "OUTPUT/full.bin"], "s-full", threads=1, fails=fails)[0]
r2 = it.leg(drv, two, ["run", 3, 1e-4, 30, "OUTPUT/half.bin"], "s-half", threads=1, fails=fails)[0]
r3 = it.leg(drv, two, ["run", 3, 1e-4, 50, "OUTPUT/cont.bin", "OUTPUT/half.bin"], "s-cont", threads=1,
            fails=fails)[0] if r2 == 0 else 1
if r1 == 0 and r3 == 0:
    for a, b in (("full.bin", "cont.bin"), ("injection-A.bin", "injection-A.bin")):
        r = it.same_bytes(os.path.join(one, "OUTPUT", a), os.path.join(two, "OUTPUT", b), "S", fails)
        if r is not None:
            print("  s: %s %d bytes, %s %d bytes, %s" % (a, r[0], b, r[1], "the same" if r[2] else "DIFFERENT"))
    ids = [(r["ID"], round(r["time"] / 1e-4)) for r in it.rows(os.path.join(two, "OUTPUT", "injection-A.bin"))]
    if ids != [(2, 19), (3, 38)]:
        fails.append("S: the continued release record holds (ID, clock / dt) %r, expected [(2, 19), (3, 38)]" % ids)

# W3: a version-3 file with the wall window as IGLOO 2.3.0 wrote it, read by this IGLOO
FIX = os.path.join(HERE, "fixtures", "w-half-2.3.0.bin")
deckW = it.make_deck(os.path.join(OUT, "deck-w3"), BOX + ["--outlet-code", 301])
dd = it.write_case(os.path.join(OUT, "w3"), deckW, "restart w3", extra=ERO)
shutil.copy(FIX, os.path.join(dd, "OUTPUT", "in.bin"))
if it.leg(drv, dd, ["run", 3, 1e-4, 0, "OUTPUT/x.bin", "OUTPUT/in.bin"], "w3", threads=1, fails=fails)[0] == 0:
    fv, _, fm, fw, fi = st.decode_pop(FIX, sites=True)
    xv, _, xm, xw, xi = st.decode_pop(os.path.join(dd, "OUTPUT", "x.bin"), sites=True)
    keys = ("ID", "i", "rng", "time", "N", "M", "m", "d", "U", "iInj", "fInj")
    live = [[tuple(str(sl[k]) for k in keys) for sl in g[1][0][1] if sl["time"] >= 0.0] for g in (fm[0], xm[0])]
    arrived = sum(x for f in (xw or {}).get("faces", []) for k, x in enumerate(f["acc"]) if k % f["shape"][0] == 1)
    sites = [(z["nReleased"], z["tLast"]) for z in xi[0]["groups"][0]] if xi else []
    print("  w3: versions %d -> %d, last ID %d, base %r, %d live slots (largest ID %d), sites %r, arrived %.17g" %
          (fv, xv, xm[0][1][0][0], xi and xi[0]["bases"], len(live[1]), max(int(z[0]) for z in live[1] or [("0",)]),
           sites[:1], arrived))
    if fv != 3 or fw is None or xv != 4 or xm[0][1][0][0] != 76 or not xi or xi[0]["bases"] != [76]:
        fails.append("W3: versions %d, %d (expected 3, 4), the file's window %s, last ID %d and bases %r (expected "
                     "76, [76])" % (fv, xv, "absent" if fw is None else "present", xm[0][1][0][0],
                                    xi and xi[0]["bases"]))
    elif live[0] != live[1] or len(live[1]) != 56 or max(int(z[0]) for z in live[1]) != 76:
        fails.append("W3: %d live slots read (the file's %d), the largest ID %r (expected 56 slots up to 76, equal)" %
                     (len(live[1]), len(live[0]), max([int(z[0]) for z in live[1]] or [None])))
    elif any(z != (19, 0.019) for z in [(n, round(t, 12)) for n, t in sites]) or len(sites) != 4:
        fails.append("W3: the sites (count, last release) %r, expected 19 and 0.019 s each" % sites)
    elif ([z["pending"] for z in xi[0]["groups"][0]] != [z["pending"] for z in fi[0]["groups"][0]] or
          [xi[0][k] for k in ("mass", "momentum", "energy")] != [fi[0][k] for k in ("mass", "momentum", "energy")]):
        fails.append("W3: the sites' pending mass %r and the released totals %r, the file's %r and %r" %
                     ([z["pending"] for z in xi[0]["groups"][0]], [xi[0][k] for k in ("mass", "momentum", "energy")],
                      [z["pending"] for z in fi[0]["groups"][0]], [fi[0][k] for k in ("mass", "momentum", "energy")]))
    elif xw != fw or arrived != 7.7272727272727286e-05:
        fails.append("W3: the wall window read %s the file's, the arrived mass %.17g (expected 7.7272727272727286e-05)"
                     % ("equals" if xw == fw else "differs from", arrived))

it.finish(fails, "step-inj-restart", "200 + 200 steps with injection through a version-4 file are 400 in one go")

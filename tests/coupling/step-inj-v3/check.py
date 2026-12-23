#!/usr/bin/env python3
"""step-inj-v3: the version-3 population file against other decks, a version-1 file read by an injecting run, and the
set-up load.

Decks from tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1 (four 401 cells; variants with cells
rewritten 400), NoDrag, NoHeat, dt = 1e-4; a refusal is read_population's: stepdrive exits 1 with ' [FAIL] <why>'.
  V1  50 steps of deck J (N = 3) -> v3.bin; deck J3 (cell (2, 2) a 400 cell: 3 sites) reads it: refused,
      'material A group 1 holds 4 injection sites, the run 3'
  V2  the sites (1, 1), (2, 1) -> k1.bin; a deck of sites (1, 1), (2, 2) reads it: refused, '2 injection sites in the
      file and 2 in the run: site 2 is face cell (1,1,2,1) in the file, (1,1,2,2) in the run'
  V3  deck J with N = 0 reads v3.bin: refused, 'holds 4 injection sites, the run 0'
  V4  50 steps of deck J with N = 0 -> v1.bin (version 1, time 5e-3 s); deck J with N = 3 reads it and runs 50 steps:
      the first release at 6e-3 s (the file's time + 10 dt), M = 10 dt rate; INJ at START zero
  V5  v3.bin with 8 bytes appended: refused, 'holds bytes past its injection sites'
  V6  v3.bin as [IGLOO-Parameters] population of deck J (the set-up load): INJ at START = the file's totals, and
      each SITE line at START (pending, last release, releases) = the file's site, exactly (4 releases, 4e-3 s)
  V7  v3.bin with site 1's release count -1, read by deck J: refused, 'injection site 1 (face cell (1,1,1,1)) has a
      negative release count: -1', no step
  V8  site 1's pending mass NaN, -1 and +inf: refused, '... has a pending mass that is not finite and >= 0: <value>
      kg', no step
  V9  site 1's last release time NaN: refused, '... has a last release time that is not finite: NaN s', no step
  V10 material A's released mass NaN, its momentum z +inf: refused, 'material A has a released total that is not
      finite: mass <value> kg, ...', no step
  V11 nothing of a refused file's section reaches the run (stepdrive readstate): v3.bin read by deck J3 (the count),
      v3.bin with site 4's pending mass NaN (the last check), v3.bin with 8 bytes appended (refused after the
      section): after each refusal INJ 0 is zero and every SITE line is the reset site (pending 0, last release the
      file's time, 0 releases), while v3.bin holds a mass > 0 and 4 releases a site
Usage: check.py <stepdrive>"""
import math
import os
import shutil
import struct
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


def deck_of(tag, keep):
    d = it.make_deck(os.path.join(OUT, "deck-" + tag), BOX)
    it.rewrite_inlets(d, lambda m, n, p: (401, p) if (m, n) in keep else None)
    return d


deckJ = deck_of("j", it.site_order(2, 2))
deckJ3 = deck_of("j3", [(1, 1), (1, 2), (2, 1)])
deckK1 = deck_of("k1", [(1, 1), (2, 1)])
deckK2 = deck_of("k2", [(1, 1), (2, 2)])


def write(tag, deck, n, bc="parcels-per-cell = 3"):
    dd = it.write_case(os.path.join(OUT, tag), deck, tag, bc=bc)
    rc = it.leg(drv, dd, ["run", 3, 1e-4, n, "OUTPUT/%s.bin" % tag], tag, threads=1, fails=fails)[0]
    f = os.path.join(dd, "OUTPUT", "%s.bin" % tag)
    if rc == 0 and not os.path.isfile(f):
        fails.append("%s: the run wrote no %s.bin" % (tag, tag))
    return f if rc == 0 and os.path.isfile(f) else None


def refused(tag, deck, pop, text, bc="parcels-per-cell = 3"):
    dd = it.write_case(os.path.join(OUT, tag), deck, tag, bc=bc)
    shutil.copy(pop, os.path.join(dd, "OUTPUT", "in.bin"))
    rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 1, "OUTPUT/x.bin", "OUTPUT/in.bin"], tag, threads=1,
                               expect_rc=None)
    steps = [ln for ln in log if ln.split()[:1] in (["START"], ["STEP"])]
    if rc != 1 or text not in out or steps or os.path.exists(os.path.join(dd, "OUTPUT", "x.bin")):
        fails.append("%s: rc %d, %r %s in stdout, %d START/STEP lines, x.bin %s" %
                     (tag, rc, text, "found" if text in out else "NOT found", len(steps),
                      "written" if os.path.exists(os.path.join(dd, "OUTPUT", "x.bin")) else "absent"))
    else:
        print("  %s: refused: ...%s" % (tag, text))


def patched(tag, src, what, value, k=0):
    """src with one value of its injection section replaced (decode_pop's offsets): site k's (from 0) pending, tLast
    or nReleased, or total k (0 the mass, 1-3 the momentum, 4 the energy) of material A; read back before it is
    used. The path, or None after a FAIL line."""
    try:
        inj = st.decode_pop(src, sites=True)[4]
        o = inj[0]["off"] + 8 * k if what == "total" else inj[0]["groups"][0][k]["off"]
    except (OSError, ValueError, IndexError, TypeError, struct.error) as e:
        fails.append("%s: %s holds no site %d to patch (%s)" % (tag, os.path.basename(src), k + 1, e))
        return None
    fmt, at, field = {"pending": ("<d", 16, "pending"), "tLast": ("<d", 24, "tLast"),
                      "nReleased": ("<i", 32, "nReleased"), "total": ("<d", 0, None)}[what]
    b = bytearray(open(src, "rb").read())
    struct.pack_into(fmt, b, o + at, value)
    dst = os.path.join(OUT, tag + ".bin")
    open(dst, "wb").write(bytes(b))
    try:
        got = st.decode_pop(dst, sites=True)[4][0]
        got = ([got["mass"]] + got["momentum"] + [got["energy"]])[k] if field is None else got["groups"][0][k][field]
    except (OSError, ValueError, IndexError, TypeError, struct.error) as e:
        fails.append("%s: the patched file does not decode (%s)" % (tag, e))
        return None
    if not (got == value or (math.isnan(got) and math.isnan(value))):
        fails.append("%s: the patched file holds %r, not %r" % (tag, got, value))
        return None
    return dst


def reset_state(tag, deck, pop, text, t0):
    """stepdrive readstate of pop on deck: refused with text; INJ 0 zero and every site (pending 0, last release
    t0, 0 releases)."""
    dd = it.write_case(os.path.join(OUT, tag), deck, tag)
    shutil.copy(pop, os.path.join(dd, "OUTPUT", "in.bin"))
    rc, out, err, log = it.leg(drv, dd, ["readstate", "OUTPUT/in.bin"], tag, threads=1, fails=fails)
    read = [ln for ln in log if ln.startswith("READ ")]
    why = read[0].split("|", 1)[1].rsplit("|", 1)[0] if read and read[0].count("|") >= 2 else None
    d = it.parse(log)
    sites = [(s["pending"], s["tLast"], s["nReleased"]) for s in d["SITE"]]
    if rc != 0 or why is None or text not in why:
        fails.append("%s: rc %d, the read gave %r (expected a refusal with %r)" % (tag, rc, why, text))
    elif d["INJ"].get(0) != [0.0] * 6 or not sites or any(s != (0.0, t0, 0) for s in sites):
        fails.append("%s: refused, but INJ 0 %r and the sites %r (expected zeros and (0, %r, 0) each)" %
                     (tag, d["INJ"].get(0), sites, t0))
    else:
        print("  %s: refused (...%s), the %d sites and the totals at their reset" % (tag, text, len(sites)))


v3 = write("v3", deckJ, 50)
k1 = write("k1", deckK1, 50)
v1 = write("v1", deckJ, 50, bc="parcels-per-cell = 0")
if v3:
    if st.decode_pop(v3)[0] != 3:
        fails.append("V1: v3.bin is not version 3")
    refused("v1-count", deckJ3, v3, "material A group 1 holds 4 injection sites, the run 3")
    refused("v3-nosites", deckJ, v3, "material A group 1 holds 4 injection sites, the run 0", bc="parcels-per-cell = 0")
    tail = os.path.join(OUT, "v3-tail.bin")
    open(tail, "wb").write(open(v3, "rb").read() + b"\0" * 8)
    refused("v5-tail", deckJ, tail, "holds bytes past its injection sites")
    dd = it.write_case(os.path.join(OUT, "v6"), deckJ, "v6", pop="population = OUTPUT/in.bin")
    shutil.copy(v3, os.path.join(dd, "OUTPUT", "in.bin"))
    rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 1, "OUTPUT/x.bin"], "v6", threads=1, fails=fails)
    pop = st.decode_pop(v3, sites=True) if rc == 0 else None
    if pop is not None and not pop[4]:
        fails.append("V6: v3.bin holds no injection section (version %d)" % pop[0])
        pop = None
    if pop is not None:
        inj = pop[4][0]
        got = it.parse(log)["INJ"].get(0)
        pend = sum(s["pending"] for s in inj["groups"][0])
        if got is None or it.rel(got[0], inj["mass"]) > 1e-15 or it.rel(got[5], pend) > 1e-15:
            fails.append("V6: INJ at START %r, the file's mass %r" % (got, inj["mass"]))
        sites = [(s["pending"], s["tLast"], s["nReleased"]) for s in it.parse(log)["SITE"]]
        file_ = [(s["pending"], s["tLast"], s["nReleased"]) for s in inj["groups"][0]]
        if sites != file_ or [s[2] for s in file_] != [4] * 4 or any(abs(s[1] - 4e-3) > 1e-15 for s in file_):
            fails.append("V6: the sites at START %r, the file's %r (expected 4 releases each, the last at 4e-3 s)" %
                         (sites, file_))
if v3:
    SITE1 = "material A group 1, injection site 1 (face cell (1,1,1,1))"
    PEND = SITE1 + " has a pending mass that is not finite and >= 0: "
    TOT = "material A has a released total that is not finite: mass "
    NAN, INF = float("nan"), float("inf")
    legs = [("v7-count", "nReleased", -1, 0, SITE1 + " has a negative release count: -1"),
            ("v8-pending-nan", "pending", NAN, 0, PEND + "NaN kg"),
            ("v8-pending-neg", "pending", -1.0, 0, PEND + "-1.000000E+00 kg"),
            ("v8-pending-inf", "pending", INF, 0, PEND),
            ("v9-tlast-nan", "tLast", NAN, 0, SITE1 + " has a last release time that is not finite: NaN s"),
            ("v10-mass-nan", "total", NAN, 0, TOT + "NaN kg"),
            ("v10-momz-inf", "total", INF, 3, TOT)]
    for tag, what, value, k, text in legs:
        pop = patched(tag, v3, what, value, k)
        if pop:
            refused(tag, deckJ, pop, text)
    try:
        _, t3, _, _, inj3 = st.decode_pop(v3, sites=True)
        own = [s["nReleased"] for s in inj3[0]["groups"][0]]
    except (OSError, ValueError, IndexError, TypeError, struct.error) as e:
        t3, inj3, own = None, None, []
        fails.append("V11: v3.bin does not decode (%s)" % e)
    if inj3 and (not inj3[0]["mass"] > 0 or own != [4] * 4):
        fails.append("V11: v3.bin holds the mass %r and the releases %r: a reset would not show" %
                     (inj3[0]["mass"], own))
    elif inj3:
        reset_state("v11-count", deckJ3, v3, "material A group 1 holds 4 injection sites, the run 3", t3)
        late = patched("v11-late", v3, "pending", float("nan"), 3)
        if late:
            reset_state("v11-late", deckJ, late, "material A group 1, injection site 4 (face cell (1,1,2,2)) has a "
                        "pending mass that is not finite and >= 0: NaN kg", t3)
        reset_state("v11-tail", deckJ, tail, "holds bytes past its injection sites", t3)
if k1:
    refused("v2-key", deckK2, k1, "2 injection sites in the file and 2 in the run: site 2 is face cell (1,1,2,1) in "
            "the file, (1,1,2,2) in the run")
if v1:
    if st.decode_pop(v1)[0] != 1:
        fails.append("V4: v1.bin is not version 1")
    dd = it.write_case(os.path.join(OUT, "v4"), deckJ, "v4")
    shutil.copy(v1, os.path.join(dd, "OUTPUT", "in.bin"))
    rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 50, "OUTPUT/x.bin", "OUTPUT/in.bin"], "v4", threads=1,
                               fails=fails)
    if rc == 0:
        r = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
        z = it.parse(log)["INJ"].get(0)
        if not r or it.rel(r[0]["time"], 6e-3) > 1e-12 or it.rel(r[0]["M"], 10 * 1e-4 * RATE) > 1e-12:
            fails.append("V4: first release %r, expected 6e-3 s and %.16e kg" %
                         ((r[0]["time"], r[0]["M"]) if r else None, 10 * 1e-4 * RATE))
        if z != [0.0] * 6:
            fails.append("V4: INJ at START %r, expected zeros" % z)

it.finish(fails, "step-inj-v3", "version 3 refused by other sites and by values out of range, nothing of a refused "
          "section applied, version 1 read by an injecting run")

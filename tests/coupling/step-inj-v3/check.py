#!/usr/bin/env python3
"""step-inj-v3: the population file with sites (version 4) against other decks, a version-3 file of IGLOO 2.2.0 and a
version-1 file read by an injecting run, and the set-up load.

Decks from tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1 (four 401 cells; variants with cells
rewritten 400), NoDrag, NoHeat, dt = 1e-4; a refusal is read_population's: stepdrive exits 1 with ' [FAIL] <why>'.
  V1  50 steps of deck J (N = 3) -> v3.bin; deck J3 (cell (2, 2) a 400 cell: 3 sites) reads it: refused,
      'material A group 1 holds 4 injection sites, the run 3'
  V2  the sites (1, 1), (2, 1) -> k1.bin; a deck of sites (1, 1), (2, 2) reads it: refused, '2 injection sites in the
      file and 2 in the run: site 2 is face cell (1,1,2,1) in the file, (1,1,2,2) in the run'
  V3  deck J with N = 0 reads v3.bin: refused, 'holds 4 injection sites, the run 0'
  V4  50 steps of deck J with N = 0 -> v1.bin (rewritten as version 1 by tools/step_tools.to_version1, time 5e-3 s);
      deck J with N = 3 reads it and runs 50 steps:
      the first release at 6e-3 s (the file's time + 10 dt), M = 10 dt rate; INJ at START zero
  V5  v3.bin without its record section (tools/step_tools.without_records) and with 8 bytes appended: refused, 'holds
      bytes past its injection sites'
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
      v3.bin with site 4's pending mass NaN (the last value check), V5's file (refused after the
      section): after each refusal INJ 0 is zero and every SITE line is the reset site (pending 0, last release the
      file's time, 0 releases), while v3.bin holds a mass > 0 and 4 releases a site
  V12 v3.bin (version 4, lastID 16) rewritten as IGLOO 2.2.0's version 3 with its lastID 1000 (tools/step_tools
      .to_version3); deck J reads it and runs 50 steps: the ID base is the file's lastID and the counts its sites'
      (4), so the first four releases (at 5e-3 s, site order) are IDs 1000 + s + 4 x 4 = 1017-1020
  V13 the ID base refused, each file passing every later check: group 1's base -1 with every site's count raised
      to 100 ('has a negative ID base: -1'), its base 17 above its lastID 16 ('has the ID base 17, above its
      largest ID given, 16'), site 1's count 3 with parcel 13 = 0 + 1 + 4 x 3 in flight ('parcel 13 holds an ID
      that injection site 1 gives again from its release count 3 (ID base 0)'), no step
  V14 the base set only from a file read whole (stepdrive readstate, its BASE line): v3.bin with base 5 read whole
      gives BASE 5; with base 5 and site 4's count 1, refused by the section's last check (parcel 13 = 5 + 4 + 4 x 1),
      it gives the group's lastID as the refused read leaves it, 16 (neither the file's base 5 nor the base before, 0)
  V15 a parcel in flight above its group's lastID: v3.bin with group 1's lastID 15 (parcel 16 in flight; every other
      check passes): refused, 'parcel 16 of A holds an ID above its group's largest ID given, 15', no step
  V16 the slots a refused read does not reach are free (stepdrive readstate <pop> <pop2>): v3.bin read whole, then
      v3.bin with group 1's lastID 8 cut after its slot 4, refused ('ends before its last slot'): BASE 8 and
      LIVE 4 4 (slots 1-4 in flight, the largest ID 4, not above the base)
  V17 v1.bin (version 1, no parcel) with group 1's lastID -5: refused, 'material A group 1 has a negative largest ID
      given: -5', no step
  V18 v3.bin with its sections word 13 (bit 8 set beside the sites' 1 and the records' 4): refused, 'holds the
      sections word 13: bits other than 1 (sites), 2 (wall window) and 4 (records) are unknown', no step
  V19 v3.bin with site 1's release count 2147483647 (the largest default integer; its next ID 8589934589 fits
      int64), 50 steps of deck J: the run stops, 'material A group 1, injection site 1 has released 2147483647
      parcels, the most its release count holds'
  V20 k1.bin (2 sites) with group 1's lastID and ID base 2**63 - 2 and both counts 0, 50 steps of deck K1: site 1
      may release 2**63 - 1, site 2's ID would pass it: the run stops with the 64-bit limit's text, every release
      ID in (2**63 - 2, 2**63 - 1]
  V21 two groups (deck F: --families 2, the four cells 401, 4 sites a group): 50 steps -> f2.bin (last IDs 16 and
      16, bases 0 and 0, counts 4); group 2's ID base set to its last ID 16; 50 more steps from it: the release
      record's (group, ID) pairs = each group's own base + s + 4 k over its sites' counts in f2.bin and in end.bin
      (group 1 from 17, group 2 from 33), each group releasing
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
    or nReleased, total k (0 the mass, 1-3 the momentum, 4 the energy) or the ID base of material A's group 1; read
    back before it is used. The path, or None after a FAIL line."""
    try:
        inj = st.decode_pop(src, sites=True)[4]
        o = (inj[0]["off"] + 8 * k if what == "total" else inj[0]["boffs"][0] if what == "base"
             else inj[0]["groups"][0][k]["off"])
        if o is None:
            raise ValueError("no ID base in a version-%d file" % st.decode_pop(src)[0])
    except (OSError, ValueError, IndexError, TypeError, KeyError, struct.error) as e:
        fails.append("%s: %s holds no %s to patch (%s)" % (tag, os.path.basename(src),
                                                           "ID base" if what == "base" else "site %d" % (k + 1), e))
        return None
    fmt, at, field = {"pending": ("<d", 16, "pending"), "tLast": ("<d", 24, "tLast"),
                      "nReleased": ("<i", 32, "nReleased"), "total": ("<d", 0, None), "base": ("<q", 0, "base")}[what]
    b = bytearray(open(src, "rb").read())
    struct.pack_into(fmt, b, o + at, value)
    dst = os.path.join(OUT, tag + ".bin")
    open(dst, "wb").write(bytes(b))
    try:
        got = st.decode_pop(dst, sites=True)[4][0]
        got = (([got["mass"]] + got["momentum"] + [got["energy"]])[k] if field is None else got["bases"][0]
               if field == "base" else got["groups"][0][k][field])
    except (OSError, ValueError, IndexError, TypeError, KeyError, struct.error) as e:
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
if v1:
    st.to_version1(v1, v1)
if v3:
    if st.decode_pop(v3)[0] != 4:
        fails.append("V1: v3.bin is not version 4")
    refused("v1-count", deckJ3, v3, "material A group 1 holds 4 injection sites, the run 3")
    refused("v3-nosites", deckJ, v3, "material A group 1 holds 4 injection sites, the run 0", bc="parcels-per-cell = 0")
    tail = os.path.join(OUT, "v3-tail.bin")
    st.without_records(v3, tail)
    open(tail, "ab").write(b"\0" * 8)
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

if v3 and st.decode_pop(v3)[0] == 4:
    old = os.path.join(OUT, "v12-in.bin")
    st.to_version3(v3, old, last=1000)
    dd = it.write_case(os.path.join(OUT, "v12"), deckJ, "v12")
    shutil.copy(old, os.path.join(dd, "OUTPUT", "in.bin"))
    rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 50, "OUTPUT/x.bin", "OUTPUT/in.bin"], "v12", threads=1,
                               fails=fails)
    if rc == 0:
        r = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
        got = [(x["ID"], x["time"]) for x in r[:4]]
        print("  v12: first releases (ID, time) %r" % got)
        if [g[0] for g in got] != [1017, 1018, 1019, 1020] or any(it.rel(g[1], 5e-3) > 1e-12 for g in got):
            fails.append("V12: the first releases after a version-3 file of lastID 1000: %r, expected IDs 1017-1020 "
                         "at 5e-3 s" % got)
    G1 = "material A group 1"
    neg = v3
    for s in range(4):
        neg = patched("v13-neg-c%d" % (s + 1), neg, "nReleased", 100, s) if neg else None
    neg = patched("v13-neg", neg, "base", -1) if neg else None
    if neg:
        refused("v13-base-neg", deckJ, neg, G1 + " has a negative ID base: -1")
    high = patched("v13-high", v3, "base", 17)
    if high:
        refused("v13-base-high", deckJ, high, G1 + " has the ID base 17, above its largest ID given, 16")
    ahead = patched("v13-ahead", v3, "nReleased", 3, 0)
    if ahead:
        refused("v13-ahead", deckJ, ahead, G1 + ": parcel 13 holds an ID that injection site 1 gives again from its "
                "release count 3 (ID base 0)")

    def base_read(tag, pop, text, want):
        """stepdrive readstate of pop on deck J: read whole (text None) or refused with text; the BASE line of
        group 1 is want."""
        dd = it.write_case(os.path.join(OUT, tag), deckJ, tag)
        shutil.copy(pop, os.path.join(dd, "OUTPUT", "in.bin"))
        rc, out, err, log = it.leg(drv, dd, ["readstate", "OUTPUT/in.bin"], tag, threads=1, fails=fails)
        read = [ln for ln in log if ln.startswith("READ ")]
        why = read[0].split("|", 1)[1].rsplit("|", 1)[0] if read and read[0].count("|") >= 2 else None
        base = [int(w[3]) for w in (ln.split() for ln in log) if len(w) == 4 and w[0] == "BASE"]
        if rc != 0 or why is None or (why != "" if text is None else text not in why) or base != [want]:
            fails.append("%s: rc %d, the read gave %r (expected %s), BASE %r (expected [%d])" %
                         (tag, rc, why, "a whole read" if text is None else "a refusal with %r" % text, base, want))
        else:
            print("  %s: %s, the ID base %d" % (tag, "read whole" if text is None else "refused", want))

    b5 = patched("v14-b5", v3, "base", 5)
    late = patched("v14-late", b5, "nReleased", 1, 3) if b5 else None
    if b5 and late:
        base_read("v14-whole", b5, None, 5)
        base_read("v14-refused", late, G1 + ": parcel 13 holds an ID that injection site 4 gives again from its "
                  "release count 1 (ID base 5)", 16)

    def last_patched(tag, src, value):
        """src with the lastID of material A's group 1 set to value (version 4: int64, 12 bytes before the group's
        first slot), read back before it is used. The path, or None after a FAIL line."""
        try:
            o = st.decode_pop(src)[2][0][1][0][1][0]["off"] - 12
            b = bytearray(open(src, "rb").read())
            struct.pack_into("<q", b, o, value)
            dst = os.path.join(OUT, tag + ".bin")
            open(dst, "wb").write(bytes(b))
            got = st.decode_pop(dst)[2][0][1][0][0]
        except (OSError, ValueError, IndexError, TypeError, KeyError, struct.error) as e:
            fails.append("%s: %s holds no lastID to patch (%s)" % (tag, os.path.basename(src), e))
            return None
        if got != value:
            fails.append("%s: the patched file holds lastID %r, not %r" % (tag, got, value))
            return None
        return dst

    low = last_patched("v15-last", v3, 15)
    if low:
        refused("v15-last", deckJ, low, "parcel 16 of A holds an ID above its group's largest ID given, 15")

    def cut_after_slot(tag, src, k):
        """src cut after slot k (from 1) of material A's group 1: the slot's end from decode_pop's offsets of src (a
        version-4 slot is 148 bytes), the cut file's length checked. The path, or None after a FAIL line."""
        try:
            slots = st.decode_pop(src)[2][0][1][0][1]
            end = slots[k - 1]["off"] + 148
            if k < len(slots) and slots[k]["off"] != end:
                raise ValueError("slot %d starts at %d, not at slot %d's end %d" % (k + 1, slots[k]["off"], k, end))
            dst = os.path.join(OUT, tag + ".bin")
            open(dst, "wb").write(open(src, "rb").read()[:end])
        except (OSError, ValueError, IndexError, TypeError, KeyError, struct.error) as e:
            fails.append("%s: %s cannot be cut after slot %d (%s)" % (tag, os.path.basename(src), k, e))
            return None
        if os.path.getsize(dst) != end:
            fails.append("%s: the cut file holds %d bytes, not %d" % (tag, os.path.getsize(dst), end))
            return None
        return dst

    low8 = last_patched("v16-last", v3, 8)
    cut = cut_after_slot("v16-cut", low8, 4) if low8 else None
    if cut:
        dd = it.write_case(os.path.join(OUT, "v16"), deckJ, "v16")
        shutil.copy(v3, os.path.join(dd, "OUTPUT", "in.bin"))
        shutil.copy(cut, os.path.join(dd, "OUTPUT", "cut.bin"))
        rc, out, err, log = it.leg(drv, dd, ["readstate", "OUTPUT/in.bin", "OUTPUT/cut.bin"], "v16", threads=1,
                                   fails=fails)
        whys = {}
        for ln in log:
            w = ln.split(" ", 1)[0]
            if w in ("READ1", "READ") and ln.count("|") >= 2:
                whys[w] = ln.split("|", 1)[1].rsplit("|", 1)[0]
        base = [int(w[3]) for w in (ln.split() for ln in log) if len(w) == 4 and w[0] == "BASE"]
        live = [(int(w[3]), int(w[4])) for w in (ln.split() for ln in log) if len(w) == 5 and w[0] == "LIVE"]
        if rc != 0 or whys.get("READ1") != "" or "ends before its last slot" not in whys.get("READ", ""):
            fails.append("v16: rc %d, the first read gave %r (expected a whole read), the second %r (expected "
                         "'ends before its last slot')" % (rc, whys.get("READ1"), whys.get("READ")))
        elif base != [8] or live != [(4, 4)] or live[0][1] > base[0]:
            fails.append("v16: BASE %r (expected [8]), LIVE %r (expected [(4, 4)]: the slots the refused read does "
                         "not reach free, the largest ID in flight not above the base)" % (base, live))
        else:
            print("  v16: refused after slot 4, the ID base 8, 4 slots in flight, the largest ID 4")

def stopped(tag, deck, pop, text, want_ids=None):
    """50 steps of deck from pop: the run stops (error-stop code) with text in stderr; want_ids(ID) True for every
    release of injection-A.bin."""
    dd = it.write_case(os.path.join(OUT, tag), deck, tag)
    shutil.copy(pop, os.path.join(dd, "OUTPUT", "in.bin"))
    rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 50, "OUTPUT/x.bin", "OUTPUT/in.bin"], tag, threads=1,
                               expect_rc=None)
    f = os.path.join(dd, "OUTPUT", "injection-A.bin")
    ids = [r["ID"] for r in it.rows(f)] if os.path.isfile(f) else []
    bad = [i for i in ids if want_ids is not None and not want_ids(i)]
    if rc != it.STOP_RC or text not in err or bad:
        fails.append("%s: rc %d (expected %d), %r %s in stderr, release IDs out of range %r" %
                     (tag, rc, it.STOP_RC, text, "found" if text in err else "NOT found", bad[:4]))
    else:
        print("  %s: stopped (...%s), release IDs %r" % (tag, text[-60:], ids))


if v1:
    try:
        name = st.decode_pop(v1)[2][0][0]
        o = 8 + 4 + 8 + 4 + 4 + len(name) + 4
        b = bytearray(open(v1, "rb").read())
        struct.pack_into("<i", b, o, -5)
        neg1 = os.path.join(OUT, "v17-last.bin")
        open(neg1, "wb").write(bytes(b))
        got = st.decode_pop(neg1)[2][0][1][0]
        if got[0] != -5 or got[1]:
            fails.append("V17: the patched file holds lastID %r and %d slots, not -5 and none" % (got[0], len(got[1])))
            neg1 = None
    except (OSError, ValueError, IndexError, struct.error) as e:
        fails.append("V17: v1.bin holds no lastID to patch (%s)" % e)
        neg1 = None
    if neg1:
        refused("v17-last-neg", deckJ, neg1, "material A group 1 has a negative largest ID given: -5")
if v3 and st.decode_pop(v3)[0] == 4:
    b = bytearray(open(v3, "rb").read())
    if struct.unpack_from("<i", b, 24)[0] != 5:
        fails.append("V18: v3.bin's sections word is %d, not 5" % struct.unpack_from("<i", b, 24)[0])
    else:
        struct.pack_into("<i", b, 24, 13)
        word = os.path.join(OUT, "v18-word.bin")
        open(word, "wb").write(bytes(b))
        refused("v18-word", deckJ, word, "holds the sections word 13: bits other than 1 (sites), 2 (wall window) and 4 "
                "(records) are unknown")
    top = patched("v19-count", v3, "nReleased", 2 ** 31 - 1, 0)
    if top:
        stopped("v19-count", deckJ, top, "material A group 1, injection site 1 has released 2147483647 parcels, the "
                "most its release count holds")
if k1 and v3 and st.decode_pop(v3)[0] == 4 and st.decode_pop(k1)[0] == 4:
    TOP = 2 ** 63 - 1
    w = last_patched("v20-last", k1, TOP - 1)
    w = patched("v20-base", w, "base", TOP - 1) if w else None
    w = patched("v20-c1", w, "nReleased", 0, 0) if w else None
    w = patched("v20-c2", w, "nReleased", 0, 1) if w else None
    if w:
        stopped("v20-top", deckK1, w, "material A group 1 has released parcel IDs up to the largest one, "
                "9223372036854775807 (parcel IDs are 64-bit integers)", lambda i: TOP - 2 < i <= TOP)

deckF = it.make_deck(os.path.join(OUT, "deck-f2"), BOX + ["--families", 2])
f2 = write("v21-f2", deckF, 50)
if f2:
    try:
        _, _, fm, _, fi = st.decode_pop(f2, sites=True)
        lasts = [gl for gl, _ in fm[0][1]]
        counts0 = [[z["nReleased"] for z in g] for g in fi[0]["groups"]]
        b = bytearray(open(f2, "rb").read())
        struct.pack_into("<q", b, fi[0]["boffs"][1], lasts[1])
        g2 = os.path.join(OUT, "v21-g2.bin")
        open(g2, "wb").write(bytes(b))
        bases = st.decode_pop(g2, sites=True)[4][0]["bases"]
    except (OSError, ValueError, IndexError, TypeError, KeyError, struct.error) as e:
        fails.append("V21: f2.bin does not hold two groups with sites (%s)" % e)
        g2 = None
    if g2 and (len(lasts) != 2 or bases != [0, lasts[1]] or lasts[1] <= 0):
        fails.append("V21: f2.bin's last IDs %r, the patched bases %r (expected two groups, bases 0 and the last ID)" %
                     (lasts, bases))
        g2 = None
    if g2:
        dd = it.write_case(os.path.join(OUT, "v21"), deckF, "v21")
        shutil.copy(g2, os.path.join(dd, "OUTPUT", "in.bin"))
        rc = it.leg(drv, dd, ["run", 3, 1e-4, 50, "OUTPUT/end.bin", "OUTPUT/in.bin"], "v21", threads=1,
                    fails=fails)[0]
        if rc == 0:
            counts1 = [[z["nReleased"] for z in g] for g in
                       st.decode_pop(os.path.join(dd, "OUTPUT", "end.bin"), sites=True)[4][0]["groups"]]
            want = sorted((g + 1, bases[g] + s + 1 + len(c0) * k) for g, (c0, c1) in enumerate(zip(counts0, counts1))
                          for s in range(len(c0)) for k in range(c0[s], c1[s]))
            got = sorted((r["group"], r["ID"]) for r in it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin")))
            new = [sum(c1) - sum(c0) for c0, c1 in zip(counts0, counts1)]
            print("  v21: bases %r, releases per group %r, the first IDs %r" % (bases, new, got[:8]))
            if got != want or min(new) < 1:
                fails.append("V21: release (group, ID) %r, expected each group's base + s + 4 k: %r (per group %r)"
                             % (got[:12], want[:12], new))

it.finish(fails, "step-inj-v3", "version 4 refused by other sites, by values out of range, by an ID base that "
          "would repeat an ID and by a parcel above its group's last ID, nothing of a refused section applied, "
          "versions 3 and 1 read by an injecting run")

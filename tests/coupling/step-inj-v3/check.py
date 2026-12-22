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
    if rc != 1 or text not in out:
        fails.append("%s: rc %d, %r %s in stdout" % (tag, rc, text, "found" if text in out else "NOT found"))
    else:
        print("  %s: refused: ...%s" % (tag, text))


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

it.finish(fails, "step-inj-v3", "version 3 refused by other sites, version 1 read by an injecting run")

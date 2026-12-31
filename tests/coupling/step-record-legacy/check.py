#!/usr/bin/env python3
"""step-record-legacy: a run continued from a population file without the record section (IGLOO 2.5.0's version 4)
appends to its records as they stand, with one warning per record file.

Fixtures (make_fixture.py, IGLOO 2.5.0's stepdrive): deck D of step-record-cut in text, the population at step 20
(popout-2.5.0.bin, version 4, sections word 1) and the records of steps 1-28; the records of the same run in binary
(outloc-A-2.5.0.bin, injection-A-2.5.0.bin; its population is the text run's byte for byte). This IGLOO continues it on the same deck, `run 3 1.37e-3 20
OUTPUT/cont.bin OUTPUT/popout.bin`, one thread, with the fixture's records at the paths (cont) and with none (bare),
in text and in binary:
  F1  cont: one warning per record file, 'the population file read records no length of it: appended to as it
      stands, so its rows after the restart state, if any, stay in it twice (a population file written by this IGLOO
      is cut exactly)'; no cut notice
  F2  each record of cont = its fixture's bytes, then the rows bare wrote after its header (two lines; binary: its
      header size), byte for byte (both sides written by the binary under test from the fixture's state)
  F3  the fixture is version 4 with the sections word 1 (sites, no record section); cont.bin holds the section
  F4  this IGLOO's population at step 20 of a one-go run (popout-1.bin) against the fixture, field by field, on what
      is exact across compilers: the version, the sections word without bit 4 (the records), the materials' names,
      the groups, each group's lastID and slot count, each slot's ID, cell and birth record, each group's idBase and
      each site's key and release count. The reals (times, masses, positions, momenta, energies, a site's pending
      mass) are not compared: the fixture was written by one compiler's build, the binary under test may be another's,
      and their last bits differ.
  F6  the fixtures continued with [IGLOO-IO] out-injection = off, `run 3 1.37e-3 20 OUTPUT/c6.bin ...`: the release
      record not written, its fixture file's bytes, modification time and inode unchanged, c6.bin's release length
      -2 (none recorded in the file read), one old-population warning (outloc-A.dat)
  F5  text, the fixture's population continued for 0 steps (`run 3 1.37e-3 0 OUTPUT/z.bin OUTPUT/popout.bin`) with
      its records at the paths and with none: z.bin records -2 for both records (no length read, no file looked at);
      continued from each z.bin with the fixture's records at the paths: one warning per record file, both records
      cont's byte for byte

Usage: check.py <stepdrive>"""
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
FIX = os.path.join(HERE, "fixtures")
DT, N, K = 1.37e-3, 40, 20
WARN = ": the population file read records no length of it: appended to as it stands, so its rows after the " \
       "restart state, if any, stay in it twice (a population file written by this IGLOO is cut exactly)"
deck = it.make_deck(os.path.join(OUT, "deck-d"), ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1])
EXT = {"ascii": "dat", "binary": "bin"}
fx = os.path.join(FIX, "popout-2.5.0.bin")
POP = {"ascii": fx, "binary": fx}
b = open(fx, "rb").read()
words = struct.unpack_from("<i", b, 8)[0], struct.unpack_from("<i", b, 24)[0]
print("  f3: the fixture's version and sections word %r" % (words,))
if words != (4, 1):
    fails.append("F3: the fixture's version and sections word %r, expected (4, 1)" % (words,))
one = it.write_case(os.path.join(OUT, "one"), deck, "legacy, one go", fmt="ascii")
r1 = it.leg(drv, one, ["out", 3, DT, N, K, "number", 0, 0, 0, "OUTPUT/full.bin"], "one", threads=1, fails=fails)[0]


def fixture_case(name, fmt, records=True, pop="popout.bin", io=""):
    """A case dir with the fixture's population as OUTPUT/<pop> and, with records, its records at the paths."""
    e = EXT[fmt]
    d = it.write_case(os.path.join(OUT, name), deck, "legacy, " + name, fmt=fmt, io=io)
    shutil.copy(POP[fmt], os.path.join(d, "OUTPUT", pop))
    if records:
        for stem in ("outloc-A", "injection-A"):
            shutil.copy(os.path.join(FIX, "%s-2.5.0.%s" % (stem, e)), os.path.join(d, "OUTPUT", "%s.%s" % (stem, e)))
    return d


def head_len(b, fmt):
    return struct.unpack_from("<q", b, 16)[0] if fmt == "binary" else len(b"".join(b.splitlines(True)[:2]))


conts = {}
for fmt in ("ascii", "binary"):
    e, tag = EXT[fmt], "" if fmt == "ascii" else "-bin"
    dd = fixture_case("cont" + tag, fmt)
    rc, out, _, _ = it.leg(drv, dd, ["run", 3, DT, N - K, "OUTPUT/cont.bin", "OUTPUT/popout.bin"], "cont" + tag,
                           threads=1, fails=fails)
    if rc == 0:
        conts[fmt] = dd
        warn = [ln for ln in out.splitlines() if ln.endswith(WARN) and ln.startswith(" [WARNING] OUTPUT/")]
        cut = [ln for ln in out.splitlines() if " rows after the restart state dropped (" in ln]
        print("  f1 %s: %d warnings %r, %d notices of a cut" % (fmt, len(warn), [ln.split(":")[0][11:] for ln in warn],
                                                               len(cut)))
        if sorted(ln.split(":")[0][11:] for ln in warn) != ["OUTPUT/injection-A." + e, "OUTPUT/outloc-A." + e] or cut:
            fails.append("F1 %s: warnings %r, cut notices %r" % (fmt, warn, cut))
        rec = st.pop_records(os.path.join(dd, "OUTPUT", "cont.bin"), fails, "F3 cont.bin")
        if rec is None:
            fails.append("F3: cont.bin holds no record section")
    bare = fixture_case("bare" + tag, fmt, records=False)
    r2 = it.leg(drv, bare, ["run", 3, DT, N - K, "OUTPUT/cont.bin", "OUTPUT/popout.bin"], "bare" + tag, threads=1,
                fails=fails)[0]
    if rc == 0 and r2 == 0:
        for stem in ("outloc-A", "injection-A"):
            fix = open(os.path.join(FIX, "%s-2.5.0.%s" % (stem, e)), "rb").read()
            new = open(os.path.join(bare, "OUTPUT", "%s.%s" % (stem, e)), "rb").read()
            got = open(os.path.join(dd, "OUTPUT", "%s.%s" % (stem, e)), "rb").read()
            head = head_len(new, fmt)
            ok = head > 0 and got == fix + new[head:]
            print("  f2 %s: %s: the fixture %d bytes + the %d bytes bare wrote after its header: %s" %
                  (fmt, stem, len(fix), len(new) - head, "the continued file" if ok else "NOT the continued file"))
            if not ok:
                fails.append("F2 %s: %s is not the fixture followed by the rows the bare continuation wrote" %
                             (fmt, stem))

# F5: a save before the first step, with the records at the paths and without, carries -2 for both; a continuation
# from either save, the fixture's records at the paths, appends to them as F1's does
for tag, records in (("zero", True), ("zero-bare", False)):
    z = fixture_case(tag, "ascii", records=records)
    if it.leg(drv, z, ["run", 3, DT, 0, "OUTPUT/z.bin", "OUTPUT/popout.bin"], tag, threads=1, fails=fails)[0] != 0:
        continue
    rec = st.pop_records(os.path.join(z, "OUTPUT", "z.bin"), fails, "F5 %s z.bin" % tag)
    got = [rec["mats"][0][key] for key in ("exit", "release")] if rec else None
    print("  f5 %s: z.bin records %r" % (tag, got))
    if got != [(-2, 0), (-2, 0)]:
        fails.append("F5 %s: z.bin records %r, expected (-2, 0) for both (no length read)" % (tag, got))
        continue
    zc = fixture_case(tag + "-cont", "ascii")
    shutil.copy(os.path.join(z, "OUTPUT", "z.bin"), os.path.join(zc, "OUTPUT", "z.bin"))
    rc, out, _, _ = it.leg(drv, zc, ["run", 3, DT, N - K, "OUTPUT/cont.bin", "OUTPUT/z.bin"], tag + "-cont",
                           threads=1, fails=fails)
    warn = sorted(ln.split(":")[0][11:] for ln in out.splitlines() if ln.endswith(WARN)) if rc == 0 else None
    if rc == 0 and "ascii" in conts:
        for f in ("outloc-A.dat", "injection-A.dat"):
            it.same_bytes(os.path.join(conts["ascii"], "OUTPUT", f), os.path.join(zc, "OUTPUT", f),
                          "F5 %s %s" % (tag, f), fails)
    print("  f5 %s: the continuation's warnings %r" % (tag, warn))
    if warn != ["OUTPUT/injection-A.dat", "OUTPUT/outloc-A.dat"]:
        fails.append("F5 %s: the continuation's warnings %r, expected one per record" % (tag, warn))


d6 = fixture_case("off", "ascii", io="out-injection = off")
p6 = os.path.join(d6, "OUTPUT", "injection-A.dat")
s6 = (open(p6, "rb").read(), os.stat(p6).st_mtime_ns, os.stat(p6).st_ino)
rc6, out6, _, _ = it.leg(drv, d6, ["run", 3, DT, N - K, "OUTPUT/c6.bin", "OUTPUT/popout.bin"], "off", threads=1,
                         fails=fails)
if rc6 == 0:
    rec = st.pop_records(os.path.join(d6, "OUTPUT", "c6.bin"), fails, "F6 c6.bin")
    rel = rec["mats"][0]["release"] if rec else None
    t6 = (open(p6, "rb").read(), os.stat(p6).st_mtime_ns, os.stat(p6).st_ino)
    warn = sorted(ln.split(":")[0][11:] for ln in out6.splitlines() if ln.endswith(WARN))
    print("  f6: c6.bin's release %r, injection-A.dat unchanged %r, warnings %r" %
          (rel, [x == y for x, y in zip(s6, t6)], warn))
    if rel != (-2, 0) or s6 != t6 or warn != ["OUTPUT/outloc-A.dat"]:
        fails.append("F6: c6.bin's release %r (want -2, 0), injection-A.dat unchanged %r, warnings %r" %
                     (rel, s6 == t6, warn))


def exact(path):
    """What a population file holds that is exact across compilers (F4)."""
    b = open(path, "rb").read()
    ver, _, mats, _, inj = st.decode_pop(path, sites=True)
    word = struct.unpack_from("<i", b, 24)[0] & ~4
    groups = [(name, [(last, [(z["ID"], z["i"], z.get("iInj"), z.get("fInj")) for z in slots])
                      for last, slots in grp]) for name, grp in mats]
    sites = [(m["bases"], [[(z["key"], z["nReleased"]) for z in g] for g in m["groups"]]) for m in inj or []]
    return ver, word, groups, sites


if r1 == 0:
    try:
        a, f = exact(os.path.join(one, "OUTPUT", "popout-1.bin")), exact(fx)
    except (ValueError, struct.error) as e:
        fails.append("F4: %s" % e)
        a = f = None
    if a is not None:
        nslot = sum(len(s) for _, grp in f[2] for _, s in grp)
        print("  f4: version %d, sections word %d, %d slots: this IGLOO's population at step %d %s the fixture on its "
              "exact fields" % (f[0], f[1], nslot, K, "matches" if a == f else "does NOT match"))
        for k, what in enumerate(("version", "sections word", "materials, groups and slots", "sites")):
            if a[k] != f[k]:
                fails.append("F4: the %s differ: %r against the fixture's %r" % (what, str(a[k])[:200],
                                                                               str(f[k])[:200]))

it.finish(fails, "step-record-legacy", "a population file without the record section: its records appended to as "
          "they stand, one warning each, text and binary, also after a save before the first step")

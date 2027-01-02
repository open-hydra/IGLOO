#!/usr/bin/env python3
"""step-record-cut: a run continued from a binary population file cuts its exit and release records to what they
were at the save before it appends to them, so a run saved at step k, carried on to step k + j and continued from
step k writes each row once.

Deck D (tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1: four 401 sites), NoDrag, NoHeat, 3 stages,
dt = 1.37e-3 (a release at every site at every step, four exits at every step from step 11), one thread.
  A   text and binary: `run 3 dt 40` in one go against `out 3 dt 28 20 none 0 0 0` (the population at step 20,
      the run carried on to step 28 without a save) continued by `run 3 dt 20 ... OUTPUT/popout.bin`: outloc-A and
      injection-A byte for byte; each record's notice counts the rows of steps 21-28 (the one-go binary file's rows
      by their time) and its bytes the carried file's past the recorded length; binary: the rows past the length the
      population recorded are those its IDs give (an exit:
      live at the save or released after it; a release: released after it), and steps 21-28 each hold exits and
      releases; each record keeps its inode (cut in place)
  Z   text and binary: `out 3 dt 15 5 number 0 0 0` (the population at step 5, while the exit record holds its header
      alone; exits at steps 11-15 after it) continued by `run 3 dt 35 ... OUTPUT/popout-1.bin`: A's identity
  G   deck D with --families 2 (one material, two groups) in text, the clock from 1e6 s, where ES16.8E2 prints
      consecutive steps alike: step 20 has exits of both groups and step 21 prints its time (a binary twin shows
      both); A's identity
  C   deck D at dt = 1e-4 (releases every 10 steps from step 11, exits from step 160): 205 steps, then 4 more from
      its population (steps 206-209 write no row): each record's bytes, modification time and inode unchanged
  E   text and binary: a population written before any step (0 steps: no record of the run at the save), the
      records of another run at the paths: the continuation begins both anew with one notice each, its files the
      one-go run's byte for byte
  O   text and binary, one chain: `out 3 dt 28 20 none 0 0 0` (s1 = the population at step 20, the run carried on to
      step 28); from s1 with [IGLOO-IO] out-injection = off, `run 3 dt 10` to s2; from s2 with it on, `run 3 dt 10`:
      the second leg leaves injection-A's bytes, modification time and inode unchanged and s2 records s1's release
      length and check; the third leg's injection-A = the one-go file up to s1's release length, then the rows a
      third leg writes from s2 with no release record at its path (after its header)
  I   a population read inside a run leaves its records as they are: `run 3 dt 28 ... - --reread 28 <A's text
      population at step 20>`, its population written after the read records each record as it stands (its file's
      size and check), not the lengths of the file read
  H   A's binary population read and written again (0 steps): the same bytes; the record section decoded
      (tools/step_tools.decode_pop), each record's length its file's at the save and its check the CRC-64 of its
      last 4096 bytes up to it (step_tools.crc64, its check value first); the sections word of a file without
      sites (4), with sites (5), with a wall window (6), with both (7)
  M   two materials, binary (tools/block_run.box_deck, x = 0.15 a 301 wall, coupling/step-wall's input.ini and
      erosion/wall-flux's materials A and B), ballistic parcels: A's at 9.63 and 30.37 mm from the wall, B's at 4.71
      and 20.41 mm, 100 m/s, dt = 1e-5 (exits at steps 10, 31; 5, 21: at the save B's record one row longer than A's):
      `run 1 dt 40` against `out 1 dt 35 25 none 0 0 0` continued by `run 1 dt 15`: both exit records the one-go
      run's byte for byte, one notice (outloc-A.bin), and outloc-B.bin's bytes, modification time and inode unchanged
      by the continuation; another run's injection-A.bin at the path (the deck has no sites: no release record):
      kept, and cont.bin records no release record (-1) of either material; M2: the carried run's outloc-B.bin cut 10
      bytes short of its length at the save: the continuation stops naming it, outloc-A.bin (to cut, settled first)
      with its bytes, modification time and inode unchanged
  F   text and binary: A's carried run with step 15 limited (stepdrive --fsize) to one byte past the smaller record's
      size before it: each record's step-15 rows dropped (one cut-back warning each); the save at step 20 records each
      record's length and check as it stands; the continuation gives the one-go records without step 15's rows

Usage: check.py <stepdrive>"""
import os
import shutil
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import block_run  # noqa: E402
import inj_tools as it  # noqa: E402
import step_tools as st  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
BOX = ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1]
DT, N, K, J = 1.37e-3, 40, 20, 8
EXT = {"ascii": "dat", "binary": "bin"}
NOTE = " rows after the restart state dropped ("
ERO = "[IGLOO-Erosion]\nmodel        = none\nwall-density = 1800.0\n"


def case(name, deck, fmt, **kw):
    return it.write_case(os.path.join(OUT, name), deck, "record cut " + name, fmt=fmt, **kw)


def notices(out, size=False):
    """{file: rows} of the continuation's cut notices ({file: (rows, bytes)} with size)."""
    got = {}
    for ln in out.splitlines():
        if NOTE in ln and ln.startswith(" [IGLOO] "):
            f, rest = ln[len(" [IGLOO] "):].split(": ", 1)
            w = rest.split()
            got[os.path.basename(f)] = (int(w[0]), int(w[-2].lstrip("("))) if size else int(w[0])
    return got


def identity(tag, deck, fmt, t0=None, k=K, j=J, every=None):
    """The one-go run and the run saved at step k (every k steps, the first population popout-1.bin, when every),
    carried on to step k + j and continued from step k: (one-go dir, continued dir, the continuation's stdout), the
    records compared byte for byte, each keeping its inode; None after a failed run."""
    one, two = case(tag + "-one", deck, fmt), case(tag + "-cut", deck, fmt)
    clock = [] if t0 is None else ["-", t0]
    rule, pop = ("none", "OUTPUT/popout.bin") if every is None else ("number", "OUTPUT/popout-1.bin")
    r1 = it.leg(drv, one, ["run", 3, DT, N, "OUTPUT/full.bin"] + clock, tag + "-one", threads=1, fails=fails)[0]
    r2 = it.leg(drv, two, ["out", 3, DT, k + j, every or k, rule, 0, 0, 0, "OUTPUT/junk.bin"] + clock, tag + "-carry",
                threads=1, fails=fails)[0]
    ino = {}
    if r2 == 0:
        for stem in ("outloc-A", "injection-A"):
            f = "%s.%s" % (stem, EXT[fmt])
            shutil.copy(os.path.join(two, "OUTPUT", f), os.path.join(two, "OUTPUT", "carried-" + f))
            ino[f] = os.stat(os.path.join(two, "OUTPUT", f)).st_ino
    r3, out, _, _ = it.leg(drv, two, ["run", 3, DT, N - k, "OUTPUT/cont.bin", pop], tag + "-cont",
                           threads=1, fails=fails) if r2 == 0 else (1, "", "", [])
    if r1 or r2 or r3:
        return None
    for stem in ("outloc-A", "injection-A"):
        f = "%s.%s" % (stem, EXT[fmt])
        r = it.same_bytes(os.path.join(one, "OUTPUT", f), os.path.join(two, "OUTPUT", f), "%s %s" % (tag, f), fails)
        kept = os.stat(os.path.join(two, "OUTPUT", f)).st_ino == ino[f]
        if r is not None:
            print("  %s %s: one go %d bytes, continued %d bytes, %s, its inode %s" %
                  (tag, f, r[0], r[1], "the same" if r[2] else "DIFFERENT", "kept" if kept else "CHANGED"))
        if not kept:
            fails.append("%s %s: the continuation changed its inode" % (tag, f))
    return one, two, out


def step_of(r, release):
    """A row's step: an exit's time is its step's end, a release's its step's start."""
    return int(round(r["time"] / DT)) + (1 if release else 0)


# A: text and binary
deck = it.make_deck(os.path.join(OUT, "deck-d"), BOX)
want = {}
for fmt in ("binary", "ascii"):
    got = identity("a-" + fmt[:3], deck, fmt)
    if got is None:
        continue
    one, two, out = got
    if fmt == "binary":
        win = list(range(K + 1, K + J + 1))
        for stem, rel in (("outloc-A", False), ("injection-A", True)):
            rows = it.rows(os.path.join(one, "OUTPUT", stem + ".bin"))
            per = [sum(1 for r in rows if step_of(r, rel) == s) for s in win]
            want[stem] = sum(per)
            print("  a: %s rows per step %d-%d of the one-go run %r" % (stem, win[0], win[-1], per))
            if min(per) < 1:
                fails.append("A: %s has a step of %d-%d without a row: %r" % (stem, win[0], win[-1], per))
        # the rows past the recorded length against the IDs of the population at the save
        try:
            ver, t, mats, win_, inj, rec = st.decode_pop(os.path.join(two, "OUTPUT", "popout.bin"), sites=True,
                                                         records=True)
        except (ValueError, struct.error) as e:
            fails.append("A: popout.bin: %s" % e)
            mats, inj, rec = [("A", [])], [dict(bases=[], groups=[])], None
        live = {(g + 1, s["ID"]) for g, (_, slots) in enumerate(mats[0][1]) for s in slots if s["time"] >= 0.0}
        bases = inj[0]["bases"]
        counts = [[z["nReleased"] for z in grp] for grp in inj[0]["groups"]]

        def after(g, i):
            q = i - bases[g - 1] - 1
            ns = len(counts[g - 1])
            return q >= 0 and ns > 0 and q // ns >= counts[g - 1][q % ns]
        if rec is None:
            fails.append("A: popout.bin holds no record section")
        for stem, key, rel in () if rec is None else (("outloc-A", "exit", False), ("injection-A", "release", True)):
            path = os.path.join(two, "OUTPUT", "carried-%s.bin" % stem)
            head = open(path, "rb").read(32)
            hsz, rsz = struct.unpack_from("<qq", head, 16)
            length = rec["mats"][0][key][0]
            rows = it.rows(path)
            past = [hsz + k * rsz >= length for k in range(len(rows))]
            ids = [after(r["group"], r["ID"]) or (not rel and (r["group"], r["ID"]) in live) for r in rows]
            steps = [step_of(r, rel) > K for r in rows]
            print("  a: %s: %d rows, %d past the length %d recorded at the save, %d by the IDs, %d by the time" %
                  (stem, len(rows), sum(past), length, sum(ids), sum(steps)))
            if sum(past) != want.get(stem) or past != ids or past != steps:
                fails.append("A: %s: the rows past the recorded length (%d) are not those the IDs (%d) and the "
                             "time (%d) give, %d expected" % (stem, sum(past), sum(ids), sum(steps), want.get(stem)))
    n = notices(out, size=True)
    rec = st.pop_records(os.path.join(two, "OUTPUT", "popout.bin"), fails, "A popout.bin")
    exp = {}
    for stem, key in (("outloc-A", "exit"), ("injection-A", "release")):
        f = "%s.%s" % (stem, EXT[fmt])
        cut = os.path.getsize(os.path.join(two, "OUTPUT", "carried-" + f)) - rec["mats"][0][key][0] if rec else None
        exp[f] = (want.get(stem), cut)
    print("  a %s: notices (rows, bytes) %r, expected %r" % (fmt, n, exp))
    if n != exp:
        fails.append("A %s: the continuation's notices %r, expected (rows, bytes) %r" % (fmt, n, exp))

# Z: the save while the exit record holds its header alone
for fmt in ("ascii", "binary"):
    got = identity("z-" + fmt[:3], deck, fmt, k=5, j=10, every=5)
    if got:
        rec = st.pop_records(os.path.join(got[1], "OUTPUT", "popout-1.bin"), fails, "Z popout-1.bin")
        n = rec["mats"][0]["exit"][0] if rec else None
        b = open(os.path.join(got[0], "OUTPUT", "outloc-A." + EXT[fmt]), "rb").read()
        head = struct.unpack_from("<q", b, 16)[0] if fmt == "binary" else len(b"".join(b.splitlines(True)[:2]))
        print("  z %s: the exit length at the save %r, the header %d bytes, notices %r" % (fmt, n, head,
                                                                                         notices(got[2])))
        if n != head or "outloc-A." + EXT[fmt] not in notices(got[2]):
            fails.append("Z %s: the exit length at the save %r, the header %d bytes, notices %r" %
                         (fmt, n, head, notices(got[2])))

# G: two groups in text, the steps printed alike
deckG = it.make_deck(os.path.join(OUT, "deck-g"), BOX + ["--families", 2])
T0 = 1.0e6
twin = case("g-twin", deckG, "binary")
if it.leg(drv, twin, ["run", 3, DT, K + 1, "OUTPUT/t.bin", "-", T0], "g-twin", threads=1, fails=fails)[0] == 0:
    rows = it.rows(os.path.join(twin, "OUTPUT", "outloc-A.bin"))
    tk = struct.unpack_from("<d", open(os.path.join(twin, "OUTPUT", "t.bin"), "rb").read(20), 12)[0] - DT
    at = sorted({r["group"] for r in rows if abs(r["time"] - tk) < 0.25 * DT})
    alike = "%.8E" % tk == "%.8E" % (tk + DT)
    print("  g: step %d ends at %.17g s (%s), step %d at %s; its exits of groups %r" %
          (K, tk, "%.8E" % tk, K + 1, "%.8E" % (tk + DT), at))
    if at != [1, 2] or not alike:
        fails.append("G: step %d's exits of groups %r (expected 1 and 2), steps %d and %d printed %s" %
                     (K, at, K, K + 1, "alike" if alike else "apart"))
identity("g", deckG, "ascii", t0=T0)

# C: nothing to cut
deckC = deck
dd = case("c", deckC, "ascii")
if it.leg(drv, dd, ["run", 3, 1e-4, 205, "OUTPUT/half.bin"], "c-half", threads=1, fails=fails)[0] == 0:
    names = [os.path.join(dd, "OUTPUT", f) for f in ("outloc-A.dat", "injection-A.dat")]
    before = [(open(p, "rb").read(), os.stat(p).st_mtime_ns, os.stat(p).st_ino) for p in names]
    rc, out, _, _ = it.leg(drv, dd, ["run", 3, 1e-4, 4, "OUTPUT/c.bin", "OUTPUT/half.bin"], "c-cont", threads=1,
                           fails=fails)
    if rc == 0:
        for p, (b, mt, ino) in zip(names, before):
            s = os.stat(p)
            same = (open(p, "rb").read() == b, s.st_mtime_ns == mt, s.st_ino == ino)
            print("  c: %s %d bytes: bytes, modification time, inode unchanged %r" % (os.path.basename(p), len(b),
                                                                                       same))
            if not all(same) or not b:
                fails.append("C: %s: bytes, modification time, inode unchanged %r" % (os.path.basename(p), same))
        if notices(out) or "[WARNING]" in out:
            fails.append("C: the continuation printed a notice or a warning: %r" %
                         [ln for ln in out.splitlines() if NOTE in ln or "[WARNING]" in ln])

# E: no record at the save, another run's records at the paths
for fmt in ("ascii", "binary"):
    e = EXT[fmt]
    sx = "" if fmt == "ascii" else "-bin"
    one, two = case("e-one" + sx, deck, fmt), case("e-cut" + sx, deck, fmt)
    stale = os.path.join(OUT, "a-%s-one" % fmt[:3], "OUTPUT")
    names = ("outloc-A." + e, "injection-A." + e)
    r1 = it.leg(drv, one, ["run", 3, DT, 30, "OUTPUT/full.bin"], "e-one", threads=1, fails=fails)[0]
    r2 = it.leg(drv, two, ["run", 3, DT, 0, "OUTPUT/zero.bin"], "e-zero", threads=1, fails=fails)[0]
    if r2 != 0:
        continue
    rec = st.pop_records(os.path.join(two, "OUTPUT", "zero.bin"), fails, "E zero.bin")
    print("  e %s: zero.bin's records %r" % (fmt, rec and rec["mats"],))
    if not rec or rec["mats"][0]["exit"][0] != -1 or rec["mats"][0]["release"][0] != -1:
        fails.append("E %s: zero.bin records %r, expected no record (-1) of either" % (fmt, rec and rec["mats"],))
    for f in names:
        if os.path.isfile(os.path.join(stale, f)):
            shutil.copy(os.path.join(stale, f), os.path.join(two, "OUTPUT", f))
        else:
            fails.append("E: no stale %s (leg A did not run)" % f)
    r3, out, _, _ = it.leg(drv, two, ["run", 3, DT, 30, "OUTPUT/cont.bin", "OUTPUT/zero.bin"], "e-cont", threads=1,
                           fails=fails)
    if r3 == 0:
        for f in names:
            n = sum(1 for ln in out.splitlines() if ln == " [IGLOO] OUTPUT/%s: the population file records no row of "
                    "it at the save: begun anew, the file there replaced" % f)
            print("  e: %s: %d notices of the file replaced" % (f, n))
            if n != 1:
                fails.append("E: %s: %d notices of the file replaced, expected 1" % (f, n))
    if r1 == 0 and r3 == 0:
        for f in names:
            r = it.same_bytes(os.path.join(one, "OUTPUT", f), os.path.join(two, "OUTPUT", f), "E " + f, fails)
            if r is not None:
                print("  e: %s: one go %d bytes, begun anew over the stale file %d bytes, %s" %
                      (f, r[0], r[1], "the same" if r[2] else "DIFFERENT"))

# O: a record switched off for one leg of a chain keeps what the save it continued from recorded
for fmt in ("ascii", "binary"):
    e = EXT[fmt]
    f = "injection-A." + e
    ref = os.path.join(OUT, "a-%s-one" % fmt[:3], "OUTPUT", f)
    dd = case("o-" + fmt[:3], deck, fmt)
    if it.leg(drv, dd, ["out", 3, DT, K + J, K, "none", 0, 0, 0, "OUTPUT/junk.bin"], "o-first", threads=1,
              fails=fails)[0] != 0 or not os.path.isfile(ref):
        fails.append("O %s: the first leg failed or A's one-go file %s is missing" % (fmt, f))
        continue
    pr = os.path.join(dd, "OUTPUT", f)
    shutil.copy(os.path.join(dd, "OUTPUT", "popout.bin"), os.path.join(dd, "OUTPUT", "s1.bin"))
    before = (open(pr, "rb").read(), os.stat(pr).st_mtime_ns, os.stat(pr).st_ino)
    case("o-" + fmt[:3], deck, fmt, io="out-injection = off")
    r2 = it.leg(drv, dd, ["run", 3, DT, 10, "OUTPUT/s2.bin", "OUTPUT/s1.bin"], "o-off", threads=1, fails=fails)[0]
    after = (open(pr, "rb").read(), os.stat(pr).st_mtime_ns, os.stat(pr).st_ino)
    rec1 = st.pop_records(os.path.join(dd, "OUTPUT", "s1.bin"), fails, "O s1.bin")
    rec2 = st.pop_records(os.path.join(dd, "OUTPUT", "s2.bin"), fails, "O s2.bin") if r2 == 0 else None
    l1, l2 = (r["mats"][0]["release"] if r else None for r in (rec1, rec2))
    print("  o %s: the second leg leaves %s unchanged %r; the release length and check at s1 %r, at s2 %r" %
          (fmt, f, [x == y for x, y in zip(before, after)], l1, l2))
    if before != after or l1 is None or l2 != l1 or l1[0] <= 0:
        fails.append("O %s: %s unchanged by the second leg %r, s2's release %r against s1's %r" %
                     (fmt, f, [x == y for x, y in zip(before, after)], l2, l1))
        continue
    bare = case("o-%s-bare" % fmt[:3], deck, fmt)
    shutil.copy(os.path.join(dd, "OUTPUT", "s2.bin"), os.path.join(bare, "OUTPUT", "s2.bin"))
    case("o-" + fmt[:3], deck, fmt)
    r3 = it.leg(drv, dd, ["run", 3, DT, 10, "OUTPUT/s3.bin", "OUTPUT/s2.bin"], "o-on", threads=1, fails=fails)[0]
    r4 = it.leg(drv, bare, ["run", 3, DT, 10, "OUTPUT/s3.bin", "OUTPUT/s2.bin"], "o-bare", threads=1, fails=fails)[0]
    if r3 == 0 and r4 == 0:
        new = open(os.path.join(bare, "OUTPUT", f), "rb").read()
        head = struct.unpack_from("<q", new, 16)[0] if fmt == "binary" else len(b"".join(new.splitlines(True)[:2]))
        want = open(ref, "rb").read()[:l1[0]] + new[head:]
        got = open(pr, "rb").read()
        print("  o %s: %s = the one-go file's first %d bytes + the %d bytes the bare third leg wrote after its header: "
              "%s" % (fmt, f, l1[0], len(new) - head, "yes" if got == want else "NO"))
        if got != want:
            fails.append("O %s: %s (%d bytes) is not the one-go file up to %d bytes then the third leg's rows (%d "
                         "bytes)" % (fmt, f, len(got), l1[0], len(want)))

# I: a read inside a run arms no record
src = os.path.join(OUT, "a-asc-cut", "OUTPUT", "popout.bin")
if os.path.isfile(src):
    dd = case("i", deck, "ascii")
    shutil.copy(src, os.path.join(dd, "OUTPUT", "pin.bin"))
    if it.leg(drv, dd, ["run", 3, DT, K + J, "OUTPUT/end.bin", "-", "--reread", K + J, "OUTPUT/pin.bin"], "i",
              threads=1, fails=fails)[0] == 0:
        rec = st.pop_records(os.path.join(dd, "OUTPUT", "end.bin"), fails, "I end.bin")
        for key, f in (("exit", "outloc-A.dat"), ("release", "injection-A.dat")):
            p = os.path.join(dd, "OUTPUT", f)
            want = (os.path.getsize(p), st.record_check(p, os.path.getsize(p)))
            got = rec["mats"][0][key] if rec else None
            print("  i: %s: recorded %r, the file's size and check %r" % (f, got, want))
            if got != want:
                fails.append("I: %s: end.bin records %r, the file as it stands %r" % (f, got, want))

# H: the round trip, the section's values, the sections words
src = os.path.join(OUT, "a-bin-cut", "OUTPUT", "popout.bin")
if os.path.isfile(src):
    dd = case("h", deck, "binary")
    shutil.copy(src, os.path.join(dd, "OUTPUT", "in.bin"))
    if it.leg(drv, dd, ["run", 3, DT, 0, "OUTPUT/x.bin", "OUTPUT/in.bin"], "h", threads=1, fails=fails)[0] == 0:
        it.same_bytes(src, os.path.join(dd, "OUTPUT", "x.bin"), "H the round trip", fails)
    # the published check value of CRC-64/XZ; crc64 returns the int64 the file holds
    if st.crc64(b"123456789") % 2 ** 64 != 0x995DC9BBDF1939FA:
        fails.append("H: step_tools.crc64 of '123456789' is %x" % (st.crc64(b"123456789") % 2 ** 64))
    rec = st.pop_records(src, fails, "H popout.bin")
    # the carried run's files at the save: the one-go run's first rows up to the length
    for key, f in (("exit", "outloc-A.bin"), ("release", "injection-A.bin")):
        n, chk = rec["mats"][0][key] if rec else (None, None)
        ref = os.path.join(OUT, "a-bin-one", "OUTPUT", f)
        got = st.record_check(ref, n) if n and n > 0 and os.path.isfile(ref) else None
        print("  h: %s: length %r, check %r, the one-go file's CRC-64 at that length %r" % (f, n, chk, got))
        if got is None or got != chk:
            fails.append("H: %s: the recorded check %r, the CRC-64 of the one-go file's bytes up to %r: %r" %
                         (f, chk, n, got))
words = {}
for tag, args, bc, extra, want_word in (("plain", BOX, "parcels-per-cell = 0", "", 4),
                                        ("sites", BOX, "parcels-per-cell = 3", "", 5),
                                        ("wall", BOX + ["--outlet-code", 301], "parcels-per-cell = 0", ERO, 6),
                                        ("all", BOX + ["--outlet-code", 301], "parcels-per-cell = 3", ERO, 7)):
    dk = deck if tag in ("plain", "sites") else os.path.join(OUT, "deck-w")
    if not os.path.isdir(dk):
        it.make_deck(dk, args)
    dd = it.write_case(os.path.join(OUT, "s-" + tag), dk, "record cut s-" + tag, bc=bc, extra=extra)
    if it.leg(drv, dd, ["run", 3, 1e-4, 20, "OUTPUT/w.bin"], "s-" + tag, threads=1, fails=fails)[0] == 0:
        b = open(os.path.join(dd, "OUTPUT", "w.bin"), "rb").read()
        words[tag] = struct.unpack_from("<i", b, 8)[0], struct.unpack_from("<i", b, 24)[0]
        if words[tag] != (4, want_word):
            fails.append("H: the %s file's version and sections word %r, expected (4, %d)" % (tag, words[tag],
                                                                                            want_word))
print("  h: version and sections word: %r" % words)

# M: two materials, A's exit record cut, B's untouched
TESTS = os.path.join(HERE, "..", "..")
POPM = [("A", 0.15 - 9.63e-3, 0.0213, 0.0171), ("A", 0.15 - 30.37e-3, 0.0388, 0.0121),
        ("B", 0.15 - 4.71e-3, 0.0417, 0.0335), ("B", 0.15 - 20.41e-3, 0.0329, 0.0283)]
mdirs = {}
for tag in ("one", "cut"):
    d = os.path.join(OUT, "m-" + tag)
    block_run.box_deck(d, ["--no-inlet", "--outlet-code", "301", "--ug", "0"],
                       open(os.path.join(TESTS, "coupling", "step-wall", "input.ini")).read())
    for f in ("phase.txt", "properties.dat"):
        shutil.copy(os.path.join(TESTS, "erosion", "wall-flux", "INPUT", f), os.path.join(d, "INPUT", f))
    with open(os.path.join(d, "pop.txt"), "w") as f:
        f.write("material group x y z u v w T d N\n")
        for m, x, y, z in POPM:
            f.write("%s 1 %r %r %r 100.0 0.0 0.0 600.0 3e-5 1e5\n" % (m, x, y, z))
    mdirs[tag] = d
r1 = it.leg(drv, mdirs["one"], ["run", 1, 1e-5, 40, "OUTPUT/full.bin"], "m-one", threads=1, fails=fails)[0]
r2 = it.leg(drv, mdirs["cut"], ["out", 1, 1e-5, 35, 25, "none", 0, 0, 0, "OUTPUT/junk.bin"], "m-carry", threads=1,
            fails=fails)[0]
fb = os.path.join(mdirs["cut"], "OUTPUT", "outloc-B.bin")
if r1 == 0 and r2 == 0 and os.path.isfile(fb):
    # M2: B refused, A (to cut, settled first) left as it was
    d2 = os.path.join(OUT, "m-refuse")
    shutil.copytree(mdirs["cut"], d2)
    rec = st.pop_records(os.path.join(d2, "OUTPUT", "popout.bin"), fails, "M2 popout.bin")
    lb = rec["mats"][1]["exit"][0] if rec else None
    if lb is None or lb <= 10:
        fails.append("M2: outloc-B.bin's length at the save %r, expected more than 10 bytes" % lb)
    else:
        pb, pa = os.path.join(d2, "OUTPUT", "outloc-B.bin"), os.path.join(d2, "OUTPUT", "outloc-A.bin")
        open(pb, "r+b").truncate(lb - 10)
        sa = (open(pa, "rb").read(), os.stat(pa).st_mtime_ns, os.stat(pa).st_ino)
        rc, out, err, _ = it.leg(drv, d2, ["run", 1, 1e-5, 15, "OUTPUT/cont.bin", "OUTPUT/popout.bin"], "m2",
                                 threads=1, expect_rc=None)
        text = "IGLOO: OUTPUT/outloc-B.bin holds %d bytes, fewer than the %d the population file recorded at the save" \
            % (lb - 10, lb)
        sa1 = (open(pa, "rb").read(), os.stat(pa).st_mtime_ns, os.stat(pa).st_ino)
        cut_a = os.path.getsize(pa) > rec["mats"][0]["exit"][0]
        print("  m2: exit %d, %s, outloc-A.bin (%s) bytes, modification time, inode unchanged %r" %
              (rc, "the stop line" if text in err else "NO stop line", "to cut" if cut_a else "NOT to cut",
               [x == y for x, y in zip(sa, sa1)]))
        if rc == 0 or text not in err or sa != sa1 or not cut_a:
            fails.append("M2: exit %d, %r %s, outloc-A.bin to cut %r and unchanged %r" %
                         (rc, text, text in err, cut_a, [x == y for x, y in zip(sa, sa1)]))
    b0, s0 = open(fb, "rb").read(), os.stat(fb)
    # a release record this run does not write (no sites): another run's file at its path stays no record of the run
    stale = os.path.join(mdirs["cut"], "OUTPUT", "injection-A.bin")
    open(stale, "wb").write(b"another run's release record\n")
    rc, out, _, _ = it.leg(drv, mdirs["cut"], ["run", 1, 1e-5, 15, "OUTPUT/cont.bin", "OUTPUT/popout.bin"], "m-cont",
                           threads=1, fails=fails)
    if rc == 0:
        rec = st.pop_records(os.path.join(mdirs["cut"], "OUTPUT", "cont.bin"), fails, "M cont.bin")
        rel = [m["release"][0] for m in rec["mats"]] if rec else None
        print("  m: the release lengths of cont.bin %r, the other run's file %s" %
              (rel, "kept" if open(stale, "rb").read() == b"another run's release record\n" else "CHANGED"))
        if rel != [-1, -1] or open(stale, "rb").read() != b"another run's release record\n":
            fails.append("M: cont.bin's release lengths %r (want -1, -1: no record of the run), the other file kept %r"
                         % (rel, open(stale, "rb").read() == b"another run's release record\n"))
        s1 = os.stat(fb)
        for f in ("outloc-A.bin", "outloc-B.bin"):
            it.same_bytes(os.path.join(mdirs["one"], "OUTPUT", f), os.path.join(mdirs["cut"], "OUTPUT", f), "M " + f,
                          fails)
        when = {m: [round(r["time"] / 1e-5) for r in it.rows(os.path.join(mdirs["one"], "OUTPUT", "outloc-%s.bin" % m))]
                for m in ("A", "B")}
        kept = (open(fb, "rb").read() == b0, s1.st_mtime_ns == s0.st_mtime_ns, s1.st_ino == s0.st_ino)
        got = notices(out)
        print("  m: exit steps A %r, B %r; notices %r; outloc-B.bin bytes, modification time, inode unchanged %r" %
              (when["A"], when["B"], got, kept))
        if when != {"A": [10, 31], "B": [5, 21]} or sorted(got) != ["outloc-A.bin"] or not all(kept):
            fails.append("M: exit steps %r (want A 10, 31; B 5, 21), notices %r (want outloc-A.bin), outloc-B.bin "
                         "kept %r" % (when, got, kept))

# F: a step whose rows do not fit before the save (its rows dropped whole in both records): the save records each
# record's length as it stands, and the continuation from it gives the one-go records without that step's rows
FS = 15
for fmt in ("binary", "ascii"):
    tag = "f-" + fmt[:3]
    ext = EXT[fmt]
    recs = ["outloc-A." + ext, "injection-A." + ext]
    one, two = case(tag + "-one", deck, fmt), case(tag + "-cut", deck, fmt)
    r1, _, _, log1 = it.leg(drv, one, ["run", 3, DT, N, "OUTPUT/full.bin", "--sizes"], tag + "-one", threads=1,
                            fails=fails)
    if r1:
        continue
    sizes = st.record_sizes(log1)
    full = {f: open(os.path.join(one, "OUTPUT", f), "rb").read() for f in recs}
    parts = {f: st.record_steps(full[f], sizes[f]) for f in recs}
    want = {f: parts[f][0] + b"".join(parts[f][1][:FS - 1]) + b"".join(parts[f][1][FS:]) for f in recs}
    # one byte past the smaller record's size after step FS - 1: neither record takes step FS's rows
    lim = min(sizes[f][FS - 2] for f in recs) + 1
    r2, out2, _, _ = it.leg(drv, two, ["out", 3, DT, K + J, K, "none", 0, 0, 0, "OUTPUT/junk.bin", "--fsize", FS, lim,
                                       "--fsize", FS + 1, -1], tag + "-carry", threads=1, fails=fails)
    if r2:
        continue
    cut = [ln for ln in out2.splitlines() if "the step's rows dropped, the record cut back to the" in ln]
    print("  %s: step %d limited to %d bytes, the carried run's cut-backs %r" % (tag, FS, lim, cut))
    if len(cut) != 2 or any(len(parts[f][1][FS - 1]) == 0 for f in recs):
        fails.append("F %s: %d cut-back warnings at step %d (expected one per record, each with rows there)"
                     % (fmt, len(cut), FS))
    rec = st.pop_records(os.path.join(two, "OUTPUT", "popout.bin"), fails, "F %s popout.bin" % fmt)
    if rec is not None:
        for f, key in zip(recs, ("exit", "release")):
            n = sizes[f][K - 1] - len(parts[f][1][FS - 1])
            got = rec["mats"][0][key]
            print("  %s: %s at the save %r, expected (%d, check)" % (tag, f, got, n))
            if got != (n, st.crc64(want[f][max(0, n - 4096):n])):
                fails.append("F %s: the save records %s as %r, expected its %d bytes as they stand and their check"
                             % (fmt, f, got, n))
    r3 = it.leg(drv, two, ["run", 3, DT, N - K, "OUTPUT/cont.bin", "OUTPUT/popout.bin"], tag + "-cont", threads=1,
                fails=fails)[0]
    if r3:
        continue
    for f in recs:
        got = open(os.path.join(two, "OUTPUT", f), "rb").read()
        print("  %s: %s continued %d bytes, the one-go file without step %d's rows %d bytes, %s"
              % (tag, f, len(got), FS, len(want[f]), "the same" if got == want[f] else "DIFFERENT"))
        if got != want[f]:
            fails.append("F %s: the continued %s is not the one-go file without the rows of step %d" % (fmt, f, FS))

it.finish(fails, "step-record-cut", "a continued run's exit and release records cut to the save: written once, "
          "untouched when nothing is to cut, begun anew without a record at the save")

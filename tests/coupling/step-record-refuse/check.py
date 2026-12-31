#!/usr/bin/env python3
"""step-record-refuse: a continued run whose records do not match the population file read, or that it cannot read
or cut, stops at its first step before it changes any file; a population file whose record section is broken is
refused when read; a record the save cannot read, or whose end is not a row's end, is saved with its length
unknown (-2) and appended to by the continuation; a refused read leaves no record armed.

Deck D of step-record-cut (four 401 sites, NoDrag, NoHeat, 3 stages, dt = 1.37e-3, one thread). A seed
`out 3 dt 28 20 none 0 0 0 OUTPUT/junk.bin` (text, and binary for R2b and N) holds popout.bin (the save at step 20, the
exit record's length L) and the records of steps 1-28; each leg continues a copy of it, `run 3 dt 20 OUTPUT/cont.bin
OUTPUT/popout.bin`. The legs that stop: a non-zero exit, the message on stderr, outloc-A and injection-A each with
its bytes, modification time and inode unchanged (both records have rows past their lengths: each would be cut).
  R1  outloc-A.dat cut to L - 10 bytes: 'holds <L - 10> bytes, fewer than the <L> the population file recorded at the
      save (rows that never reached the disk, or another run's file)'
  R2t the exit length recorded L - 1 (its check that of the first L - 1 bytes): 'does not end a row of it'
  R2b binary: the exit length L - 8 (a whole column short of a row; its check that of the first L - 8 bytes): the same
  R3  one digit of outloc-A.dat's last row before L changed: 'are not those the population file checked at the save'
  R4  injection-A.dat cut 10 bytes short of its length, the exit record (settled first) to cut: the release record's
      stop, the exit record not cut
  T1  outloc-A.dat read-only: 'cannot be written (status <n>): it is to be cut to the <L> bytes the population file
      recorded at the save (make it writable, or move it aside under a name not yet used: ...)' (skipped as root)
  T2  injection-A.dat read-only, outloc-A.dat (settled first, to cut) writable: the release record's stop, the exit
      record not cut (skipped as root)
  Q   outloc-A.dat write-only during the continuation: 'cannot be read (status <n>): a continued run checks it
      against the population file (make it readable, or move it aside under a name not yet used: ...)' (skipped as
      root)
  N   exit and release lengths -1 (a save before any step) and the binary twin outloc-A.bin of the binary seed: the
      twin's stop although the record is to begin anew; no outloc-A.dat nor injection-A.dat written
  P1  popout.bin's exit length -3: refused when read ('has a record length below -2: -3')
  P2  popout.bin's record magic changed to IGLOOXXX: 'holds no records where its sections word puts them'
  P3  popout.bin cut 8 bytes into the material's records: 'ends before its last record'
  P4  popout.bin with 8 bytes appended: 'holds bytes past its records'
  U   text, outloc-A.dat made write-only after step 10 of a 12-step run saving at step 10 (stepdrive --after-step):
      the warning 'its length at the save is unknown (its sync failed (status' (atomic-output = true, the default:
      the record forced to the disk first), popout-1.bin written, its exit length -2
      and its release length >= 0; the mode restored, the continuation from step 10: the old-population warning for
      outloc-A.dat (appended to as it stands, its first bytes kept), injection-A.dat the one-go run's (skipped as root)
  Un  U with atomic-output = nosync: no sync, the warning 'unknown (it cannot be read (status'; the same continuation
  Uh  outloc-A.dat cut to 10 bytes after step 10 (part of its header): 'unknown (its last row is cut short)', -2
  Ut  text, the last byte of injection-A.dat removed after step 10: 'unknown (its last row is cut short)', its length
      -2; the continuation appends to it after its bytes as they were (the old-population warning)
  Ub  binary, 8 bytes removed from injection-A.bin after step 10: the same; then tools/igloo_particles refuses the
      continued file (it stays visibly broken)
  Uf  the same cuts after step 9 of a 10-step run saving at step 10, so that step 10's rows go behind the cut row; the
      continuation from it (and a bare one from popout-1.bin alone, and a one-go run of 40 steps): binary (ufb) off
      its row grid,
      -2 with the warning, the continued file = the file at the save + the bare continuation's rows = the one-go file
      without the 8 bytes cut, refused by igloo_particles (if it reads it: its rows counted against the one-go
      file's); text (uft) not seen at the save, its end being a line feed: its size and check recorded, no warning,
      the continued file = the file at the save + the bare continuation's rows = the one-go file without the cut
      row's line feed, exactly one line not of 13 fields (the cut row glued to the next: what a failed append leaves
      in a text record). uft is a pin of that behaviour, the same before and after this change
  V   readstate popout.bin, then popout.bin with 8 bytes appended (refused), then a save (--save): both lengths -1
  S   a read-only previous outloc-A.dat: a 2-step run whose exit record cannot begin (one warning a step), its
      population s.bin records no exit record (length -1), the previous file kept; the file made writable, the
      continuation's outloc-A.dat = the one-go file (no exit in steps 1-2): begun anew with one notice (skipped as
      root)

Usage: check.py <stepdrive>"""
import os
import shutil
import stat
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
DT, N, K, J = 1.37e-3, 40, 20, 8
EXT = {"ascii": "dat", "binary": "bin"}
TAIL = ": the record and the population file do not belong together (move OUTPUT/%s aside under a name not yet " \
       "used: the continued run then begins it anew)"
OLD = ": the population file read records no length of it: appended to as it stands"
ROOT = os.geteuid() == 0
deck = it.make_deck(os.path.join(OUT, "deck-d"), BOX)


def seed(fmt):
    dd = it.write_case(os.path.join(OUT, "seed-" + fmt), deck, "record refusals, seed", fmt=fmt)
    rc = it.leg(drv, dd, ["out", 3, DT, K + J, K, "none", 0, 0, 0, "OUTPUT/junk.bin"], "seed", threads=1,
                fails=fails)[0]
    return dd if rc == 0 else None


def copy_of(src, name, fmt):
    dd = it.write_case(os.path.join(OUT, name), deck, "record refusals " + name, fmt=fmt)
    for f in ("popout.bin", "outloc-A." + EXT[fmt], "injection-A." + EXT[fmt]):
        shutil.copy(os.path.join(src, "OUTPUT", f), os.path.join(dd, "OUTPUT", f))
    return dd


def state(p):
    """A file's bytes, modification time and inode (None when absent)."""
    if not os.path.isfile(p):
        return None
    s = os.stat(p)
    return open(p, "rb").read(), s.st_mtime_ns, s.st_ino


def stops(tag, dd, fmt, text, hidden=()):
    """The continuation in dd stops with text (each piece of a tuple) on stderr at its first step, every record as it
    was; hidden: files made write-only for the run (their state taken before, read after the mode is restored)."""
    files = [os.path.join(dd, "OUTPUT", f + EXT[fmt]) for f in ("outloc-A.", "injection-A.")]
    before = [state(p) for p in files]
    for p in hidden:
        os.chmod(p, stat.S_IWUSR)
    rc, out, err, _ = it.leg(drv, dd, ["run", 3, DT, N - K, "OUTPUT/cont.bin", "OUTPUT/popout.bin"], tag, threads=1,
                             expect_rc=None)
    for p in hidden:
        os.chmod(p, stat.S_IRUSR | stat.S_IWUSR)
    found = all(t in err for t in ((text,) if isinstance(text, str) else text))
    kept = [state(p) == b and b is not None for p, b in zip(files, before)]
    print("  %s: exit %d, %s, outloc-A and injection-A bytes, modification time and inode unchanged %r" %
          (tag, rc, "the stop line" if found else "NO stop line", kept))
    if rc == 0 or not found or not all(kept):
        fails.append("%s: exit %d, %r %s, records unchanged %r" % (tag, rc, text, "found" if found else "not found",
                                                                    kept))
    return rc, out, err


def patched_pop(dd, fn, name="popout.bin"):
    p = os.path.join(dd, "OUTPUT", name)
    b = bytearray(open(p, "rb").read())
    rec = st.pop_records(p, fails, os.path.basename(dd))
    if rec is None:
        return
    b = fn(b, rec)
    open(p, "wb").write(bytes(b))


def refused(tag, dd, text):
    rc, out, err, _ = it.leg(drv, dd, ["run", 3, DT, N - K, "OUTPUT/cont.bin", "OUTPUT/popout.bin"], tag, threads=1,
                             expect_rc=None)
    found = (" [FAIL] " in out and text in out)
    print("  %s: exit %d, %s" % (tag, rc, "refused when read" if found else "NOT refused"))
    if rc == 0 or not found:
        fails.append("%s: exit %d, the refusal %r %s" % (tag, rc, text, "found" if found else "not found"))


def lines_with(out, *keys):
    return [ln for ln in out.splitlines() if all(k in ln for k in keys)]


def at(n, path, key="exit"):
    def fn(b, rec):
        struct.pack_into("<qq", b, rec["mats"][0]["off"] + (0 if key == "exit" else 16), n, st.record_check(path, n))
        return b
    return fn


txt, bn = seed("ascii"), seed("binary")
for name, dd in (("text", txt), ("binary", bn)):
    if dd and st.pop_records(os.path.join(dd, "OUTPUT", "popout.bin"), fails, "seed " + name) is None:
        fails.append("seed %s: popout.bin holds no record section" % name)
        txt, bn = (None, bn) if name == "text" else (txt, None)
one = it.write_case(os.path.join(OUT, "one"), deck, "record refusals, one go", fmt="ascii")
r1 = it.leg(drv, one, ["run", 3, DT, N, "OUTPUT/full.bin"], "one", threads=1, fails=fails)[0]
if txt:
    rec0 = st.decode_pop(os.path.join(txt, "OUTPUT", "popout.bin"), records=True)[3]["mats"][0]
    L, Lr = rec0["exit"][0], rec0["release"][0]
    print("  seed: the lengths at the save: exit %d of %d bytes, release %d of %d bytes" %
          (L, os.path.getsize(os.path.join(txt, "OUTPUT", "outloc-A.dat")), Lr,
           os.path.getsize(os.path.join(txt, "OUTPUT", "injection-A.dat"))))
    # R1
    dd = copy_of(txt, "r1", "ascii")
    p = os.path.join(dd, "OUTPUT", "outloc-A.dat")
    b = open(p, "rb").read()
    open(p, "wb").write(b[:L - 10])
    stops("r1", dd, "ascii", "IGLOO: OUTPUT/outloc-A.dat holds %d bytes, fewer than the %d the population file "
          "recorded at the save (rows that never reached the disk, or another run's file)" % (L - 10, L) +
          TAIL % "outloc-A.dat")
    # R2t
    dd = copy_of(txt, "r2t", "ascii")
    patched_pop(dd, at(L - 1, os.path.join(dd, "OUTPUT", "outloc-A.dat")))
    stops("r2t", dd, "ascii", "IGLOO: OUTPUT/outloc-A.dat: the length the population file recorded at the save, %d "
          "bytes, does not end a row of it" % (L - 1) + TAIL % "outloc-A.dat")
    # R3
    dd = copy_of(txt, "r3", "ascii")
    p = os.path.join(dd, "OUTPUT", "outloc-A.dat")
    b = bytearray(open(p, "rb").read())
    k = next(i for i in range(L - 20, L - 200, -1) if chr(b[i]).isdigit())
    b[k] = ord("7") if b[k] != ord("7") else ord("3")
    open(p, "wb").write(bytes(b))
    stops("r3", dd, "ascii", "IGLOO: OUTPUT/outloc-A.dat: its first %d bytes are not those the population file "
          "checked at the save" % L + TAIL % "outloc-A.dat")
    # R4: the release record refused, the exit record (to cut, settled first) left as it was
    dd = copy_of(txt, "r4", "ascii")
    p = os.path.join(dd, "OUTPUT", "injection-A.dat")
    b = open(p, "rb").read()
    open(p, "wb").write(b[:Lr - 10])
    stops("r4", dd, "ascii", "IGLOO: OUTPUT/injection-A.dat holds %d bytes, fewer than the %d the population file "
          "recorded at the save" % (Lr - 10, Lr))
    # T1, T2: a record to cut that cannot be written, the first and the second settled; Q: one that cannot be read
    if ROOT:
        print("  t, q: SKIP (root writes a read-only file, reads a write-only one)")
    else:
        for tag, f, n in (("t1", "outloc-A.dat", L), ("t2", "injection-A.dat", Lr)):
            dd = copy_of(txt, tag, "ascii")
            p = os.path.join(dd, "OUTPUT", f)
            os.chmod(p, stat.S_IRUSR)
            stops(tag, dd, "ascii", ("IGLOO: OUTPUT/%s cannot be written (status " % f,
                                     "): it is to be cut to the %d bytes the population file recorded at the save "
                                     "(make it writable, or move it aside under a name not yet used: the continued run "
                                     "then begins it anew)" % n))
            os.chmod(p, stat.S_IRUSR | stat.S_IWUSR)
        dd = copy_of(txt, "q", "ascii")
        stops("q", dd, "ascii", ("IGLOO: OUTPUT/outloc-A.dat cannot be read (status ",
                                 "): a continued run checks it against the population file (make it readable, or move "
                                 "it aside under a name not yet used: the continued run then begins it anew)"),
              hidden=[os.path.join(dd, "OUTPUT", "outloc-A.dat")])
    # P1-P4

    def neg(b, rec):
        struct.pack_into("<q", b, rec["mats"][0]["off"], -3)
        return b
    for tag, fn, text in (("p1", neg, "material A has a record length below -2: -3"),
                          ("p2", lambda b, rec: b[:rec["off"]] + b"IGLOOXXX" + b[rec["off"] + 8:],
                           "holds no records where its sections word puts them"),
                          ("p3", lambda b, rec: b[:rec["off"] + 16], "ends before its last record"),
                          ("p4", lambda b, rec: b + bytes(8), "holds bytes past its records")):
        dd = copy_of(txt, tag, "ascii")
        patched_pop(dd, fn)
        refused(tag, dd, text)
    # V: a refused read after a good one leaves no record armed
    dd = copy_of(txt, "v", "ascii")
    shutil.copy(os.path.join(dd, "OUTPUT", "popout.bin"), os.path.join(dd, "OUTPUT", "bad.bin"))
    patched_pop(dd, lambda b, rec: b + bytes(8), "bad.bin")
    rc, out, err, log = it.leg(drv, dd, ["readstate", "OUTPUT/popout.bin", "OUTPUT/bad.bin", "--save", "OUTPUT/v.bin"],
                               "v", threads=1, fails=fails)
    reads = [ln.split("|")[1] for ln in log if ln.startswith(("READ1 ", "READ ")) and "|" in ln]
    saved = [ln for ln in log if ln.startswith("SAVED ")]
    rec = st.pop_records(os.path.join(dd, "OUTPUT", "v.bin"), fails, "V v.bin") if saved == ["SAVED 0"] else None
    lens = (rec["mats"][0]["exit"][0], rec["mats"][0]["release"][0]) if rec else None
    print("  v: the reads %r, %r, the lengths recorded %r" % (reads, saved, lens))
    if rc != 0 or len(reads) != 2 or reads[0] != "" or "holds bytes past its records" not in reads[1] or \
            lens != (-1, -1):
        fails.append("V: exit %d, reads %r, saved %r, lengths %r (want -1, -1)" % (rc, reads, saved, lens))
if bn:
    Lb = st.decode_pop(os.path.join(bn, "OUTPUT", "popout.bin"), records=True)[3]["mats"][0]["exit"][0]
    dd = copy_of(bn, "r2b", "binary")
    p = os.path.join(dd, "OUTPUT", "outloc-A.bin")
    rsz = struct.unpack_from("<q", open(p, "rb").read(32), 24)[0]
    print("  r2b: the exit length %d, a row %d bytes" % (Lb, rsz))
    if rsz <= 8:
        fails.append("R2b: a row of %d bytes" % rsz)
    else:
        patched_pop(dd, at(Lb - 8, p))
        stops("r2b", dd, "binary", "IGLOO: OUTPUT/outloc-A.bin: the length the population file recorded at the save, "
              "%d bytes, does not end a row of it" % (Lb - 8) + TAIL % "outloc-A.bin")
# N: the twin refused on the path that begins the record anew
if txt and bn:
    dd = copy_of(txt, "n", "ascii")
    for f in ("outloc-A.dat", "injection-A.dat"):
        os.remove(os.path.join(dd, "OUTPUT", f))
    shutil.copy(os.path.join(bn, "OUTPUT", "outloc-A.bin"), os.path.join(dd, "OUTPUT", "outloc-A.bin"))
    twin = state(os.path.join(dd, "OUTPUT", "outloc-A.bin"))

    def none(b, rec):
        o = rec["mats"][0]["off"]
        struct.pack_into("<qqqq", b, o, -1, 0, -1, 0)
        return b
    patched_pop(dd, none)
    rc, out, err, _ = it.leg(drv, dd, ["run", 3, DT, N - K, "OUTPUT/cont.bin", "OUTPUT/popout.bin"], "n", threads=1,
                             expect_rc=None)
    text = "IGLOO: OUTPUT/outloc-A.bin holds exit records of this run in the other particle-format"
    made = [f for f in ("outloc-A.dat", "injection-A.dat") if os.path.exists(os.path.join(dd, "OUTPUT", f))]
    kept = state(os.path.join(dd, "OUTPUT", "outloc-A.bin")) == twin
    print("  n: exit %d, %s, files written %r, the twin %s" % (rc, "the stop line" if text in err else "NO stop line",
                                                                made, "unchanged" if kept else "CHANGED"))
    if rc == 0 or text not in err or made or not kept:
        fails.append("N: exit %d, %r %s, files written %r, twin kept %r" % (rc, text, text in err, made, kept))


# U: lengths the save cannot take
def unknown(tag, fmt, cmd, rec_name, reason, io=""):
    """A 12-step run saving at step 10, cmd run after step 10: (dir, the record's bytes before the continuation) when
    the save warned and recorded -2 for rec_name, else None."""
    dd = it.write_case(os.path.join(OUT, tag), deck, "record refusals " + tag, fmt=fmt, io=io)
    p = os.path.join(dd, "OUTPUT", rec_name)
    rc, out, err, _ = it.leg(drv, dd, ["out", 3, DT, 12, 10, "number", 0, 0, 0, "OUTPUT/w.bin", "--after-step", 10,
                                       cmd], tag, threads=1, fails=fails)
    if os.path.exists(p):
        os.chmod(p, stat.S_IRUSR | stat.S_IWUSR)
    warn = lines_with(out, " [WARNING] OUTPUT/%s: its length at the save is unknown (%s" % (rec_name, reason),
                      "): OUTPUT/popout-1.bin records none of it, and a run continued from it appends to the record as "
                      "it stands")
    rec = st.pop_records(os.path.join(dd, "OUTPUT", "popout-1.bin"), fails, tag + " popout-1.bin") if rc == 0 else None
    lens = (rec["mats"][0]["exit"][0], rec["mats"][0]["release"][0]) if rec else None
    key = 0 if rec_name.startswith("outloc") else 1
    print("  %s: exit %d, %d warnings, the lengths at the save %r" % (tag, rc, len(warn), lens))
    if rc != 0 or len(warn) != 1 or lens is None or lens[key] != -2 or lens[1 - key] < 0:
        fails.append("%s: exit %d, warnings %r, lengths %r (want -2 for %s, the other >= 0)" %
                     (tag, rc, warn, lens, rec_name))
        return None
    return dd, open(p, "rb").read()


def continued(tag, dd, rec_name, before):
    """The continuation from step 10: the old-population warning once for rec_name, its bytes kept and appended to."""
    rc, out, err, _ = it.leg(drv, dd, ["run", 3, DT, N - 10, "OUTPUT/cont.bin", "OUTPUT/popout-1.bin"], tag + "-cont",
                             threads=1, fails=fails)
    warn = lines_with(out, " [WARNING] OUTPUT/%s%s" % (rec_name, OLD))
    got = open(os.path.join(dd, "OUTPUT", rec_name), "rb").read()
    grown = len(got) > len(before) and got.startswith(before)
    print("  %s: %d old-population warnings, %s grown from %d to %d bytes after its bytes %s" %
          (tag, len(warn), rec_name, len(before), len(got), "kept" if grown else "NOT kept"))
    if rc != 0 or len(warn) != 1 or not grown:
        fails.append("%s: exit %d, warnings %r, %s grown after its bytes %r" % (tag, rc, warn, rec_name, grown))
    return rc


if ROOT:
    print("  u: SKIP (root reads a write-only file)")
else:
    for tag, io, reason in (("u", "", "its sync failed (status "),
                            ("un", "atomic-output = nosync", "it cannot be read (status ")):
        got = unknown(tag, "ascii", "chmod 200 OUTPUT/outloc-A.dat", "outloc-A.dat", reason, io=io)
        if got and continued(tag, got[0], "outloc-A.dat", got[1]) == 0 and r1 == 0:
            it.same_bytes(os.path.join(one, "OUTPUT", "injection-A.dat"),
                          os.path.join(got[0], "OUTPUT", "injection-A.dat"), tag.upper() + " injection-A.dat", fails)
# Uh: a record holding part of its header at a save
unknown("uh", "ascii", "truncate -s 10 OUTPUT/outloc-A.dat", "outloc-A.dat", "its last row is cut short")


def refused_by_reader(tag, path):
    """The continued binary record stays visibly broken: tools/igloo_particles refuses it; else its rows counted."""
    try:
        _, r = it.ipf.read(path)
    except ValueError as e:
        print("  %s: igloo_particles refuses %s: %s" % (tag, os.path.basename(path), str(e).split(": ", 1)[-1][:100]))
        return True, None
    return False, len(r)


# Ut, Ub: a row cut short at the end of a record at a save: its length unknown, the continuation appends to it as it
# stands, the binary record refused by the reader after it
for tag, fmt, cut in (("ut", "ascii", 1), ("ub", "binary", 8)):
    f = "injection-A." + EXT[fmt]
    got = unknown(tag, fmt, "truncate -s -%d OUTPUT/%s" % (cut, f), f, "its last row is cut short")
    if got and continued(tag, got[0], f, got[1]) == 0 and fmt == "binary":
        ok, n = refused_by_reader(tag, os.path.join(got[0], "OUTPUT", f))
        if not ok:
            fails.append("UB: igloo_particles reads the continued %s whole (%d rows): the cut row is hidden" % (f, n))

# Uf: a row cut short one step before more rows go behind it, a save after them, a continuation. Binary: off its row
# grid, the length unknown, the continued record refused by the reader (judged by the rows' content when it reads
# it). Text: not seen at the save (its end is a line feed): the size recorded, the continued file the file at the
# save plus the continuation's rows, the glued line (the cut row and the next) still in it
for tag, fmt, cut in (("uft", "ascii", 1), ("ufb", "binary", 8)):
    e = EXT[fmt]
    f = "injection-A." + e
    full = it.write_case(os.path.join(OUT, tag + "-one"), deck, "record refusals %s, one go" % tag, fmt=fmt)
    dd = it.write_case(os.path.join(OUT, tag), deck, "record refusals " + tag, fmt=fmt)
    r0 = it.leg(drv, full, ["run", 3, DT, N, "OUTPUT/full.bin"], tag + "-one", threads=1, fails=fails)[0]
    rc, out, err, _ = it.leg(drv, dd, ["out", 3, DT, 10, 10, "number", 0, 0, 0, "OUTPUT/w.bin", "--after-step", 9,
                                       "truncate -s -%d OUTPUT/%s" % (cut, f)], tag, threads=1, fails=fails)
    if r0 or rc:
        continue
    p = os.path.join(dd, "OUTPUT", f)
    at = open(p, "rb").read()
    rec = st.pop_records(os.path.join(dd, "OUTPUT", "popout-1.bin"), fails, tag + " popout-1.bin")
    got = rec["mats"][0]["release"] if rec else None
    warn = lines_with(out, " [WARNING] OUTPUT/%s: its length at the save is unknown (its last row is cut short" % f,
                      "): OUTPUT/popout-1.bin records none of it, and a run continued from it appends to the record as "
                      "it stands")
    want = (-2, 0) if fmt == "binary" else (len(at), st.record_check(p, len(at)))
    print("  %s: the release length and check at the save %r (want %r), %d warnings" % (tag, got, want, len(warn)))
    if got != want or len(warn) != (1 if fmt == "binary" else 0):
        fails.append("%s: the release length and check at the save %r, expected %r; warnings %r" %
                     (tag.upper(), got, want, warn))
    bare = it.write_case(os.path.join(OUT, tag + "-bare"), deck, "record refusals %s, bare" % tag, fmt=fmt)
    shutil.copy(os.path.join(dd, "OUTPUT", "popout-1.bin"), os.path.join(bare, "OUTPUT", "popout-1.bin"))
    r3, out3, _, _ = it.leg(drv, dd, ["run", 3, DT, N - 10, "OUTPUT/cont.bin", "OUTPUT/popout-1.bin"], tag + "-cont",
                            threads=1, fails=fails)
    r4 = it.leg(drv, bare, ["run", 3, DT, N - 10, "OUTPUT/cont.bin", "OUTPUT/popout-1.bin"], tag + "-bare",
                threads=1, fails=fails)[0]
    if r3 or r4:
        continue
    new = open(os.path.join(bare, "OUTPUT", f), "rb").read()
    hb = struct.unpack_from("<q", new, 16)[0] if fmt == "binary" else len(b"".join(new.splitlines(True)[:2]))
    cont = open(p, "rb").read()
    same = cont == at + new[hb:]
    print("  %s: the continued %s = the file at the save + the bare continuation's rows: %s" %
          (tag, f, "yes" if same else "NO"))
    if fmt == "binary":
        ok, n = refused_by_reader(tag, p)
        if not ok:
            ref = open(os.path.join(full, "OUTPUT", f), "rb").read()
            h, r = struct.unpack_from("<qq", ref, 16)
            runs = {ref[i:i + r] for i in range(h, len(ref), r)}
            h2 = struct.unpack_from("<q", cont, 16)[0]
            alien = sum(1 for i in range(h2, len(cont), r) if cont[i:i + r] not in runs)
            fails.append("UFB: igloo_particles accepts the continued %s: %d rows, %d of them not rows of the run" %
                         (f, n, alien))
        ref = open(os.path.join(full, "OUTPUT", f), "rb").read()
        j = next((i for i in range(min(len(ref), len(cont))) if ref[i] != cont[i]), None)
        exact = j is not None and ref[:j] + ref[j + cut:] == cont
        print("  %s: the continued file = the one-go file without the cut row's last %d bytes: %s" %
              (tag, cut, "yes" if exact else "NO"))
        if not same or not exact:
            fails.append("UFB: the continued %s: the file at the save + the continuation's rows %s, the one-go file "
                         "without the cut bytes %s" % (f, same, exact))
    else:
        # the one-go file with one line feed taken out (the cut row's): the run's rows, one pair glued
        ref = open(os.path.join(full, "OUTPUT", f), "rb").read()
        j = next((i for i in range(min(len(ref), len(cont))) if ref[i] != cont[i]), None)
        exact = j is not None and ref[j:j + 1] == b"\n" and ref[:j] + ref[j + 1:] == cont
        glued = [len(ln.split()) for ln in cont.splitlines(True)[2:] if len(ln.split()) != 13]
        print("  %s: the continued file = the one-go file without the cut row's line feed: %s; lines not of 13 fields "
              "%r" % (tag, "yes" if exact else "NO", glued))
        if not same or not exact or len(glued) != 1:
            fails.append("UFT: the continued %s: the file at the save + the continuation's rows %s, the one-go file "
                         "without one line feed %s, the lines not of 13 fields %r (want one)" % (f, same, exact, glued))

# S: a record whose begin failed, a previous file at its path, then a save: no length, begun anew by the continuation
if ROOT:
    print("  s: SKIP (root writes a read-only file)")
elif r1 == 0:
    dd = it.write_case(os.path.join(OUT, "s"), deck, "record refusals s", fmt="ascii")
    p = os.path.join(dd, "OUTPUT", "outloc-A.dat")
    stale = b"a previous run's exit record\n"
    open(p, "wb").write(stale)
    os.chmod(p, stat.S_IRUSR)
    rc, out, err, _ = it.leg(drv, dd, ["run", 3, DT, 2, "OUTPUT/s.bin"], "s-first", threads=1, fails=fails)
    os.chmod(p, stat.S_IRUSR | stat.S_IWUSR)
    warned = len(lines_with(out, "[WARNING] OUTPUT/outloc-A.dat was not written (status"))
    rec = st.pop_records(os.path.join(dd, "OUTPUT", "s.bin"), fails, "S s.bin") if rc == 0 else None
    n = rec["mats"][0]["exit"][0] if rec else None
    print("  s: the begin refused at %d steps, the previous file %s, the exit length recorded %s" %
          (warned, "kept" if open(p, "rb").read() == stale else "CHANGED", n))
    if rc != 0 or warned != 2 or open(p, "rb").read() != stale or n != -1:
        fails.append("S: exit %s, %d warnings (want 2), the exit length recorded %s (want -1)" % (rc, warned, n))
    else:
        rc, out, err, _ = it.leg(drv, dd, ["run", 3, DT, N - 2, "OUTPUT/cont.bin", "OUTPUT/s.bin"], "s-cont", threads=1,
                                 fails=fails)
        r = it.same_bytes(os.path.join(one, "OUTPUT", "outloc-A.dat"), p, "S outloc-A.dat", fails)
        note = lines_with(out, " [IGLOO] OUTPUT/outloc-A.dat: the population file records no row of it at the save: "
                          "begun anew, the file there replaced")
        print("  s: the continuation's exit record %s the one-go run's (no exit in steps 1-2), %d notices" %
              ("is" if r and r[2] else "is NOT", len(note)))
        if len(note) != 1:
            fails.append("S: %d notices of the file replaced, expected 1" % len(note))

it.finish(fails, "step-record-refuse", "records that do not match the population file stop the continuation before "
          "any change, so does one it cannot read or, to cut or widen, write; a broken record section is refused; a "
          "record the save cannot read or whose end is not a row's end is saved unknown and appended to")

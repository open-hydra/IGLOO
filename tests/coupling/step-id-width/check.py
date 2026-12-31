#!/usr/bin/env python3
"""step-id-width: the ID column of a time-accurate run's particle files prints every ID whole and apart from the
field before it, and a run continued from files begun at 8 characters keeps their rows.

Deck J (tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1: its four inlet cells 401, one site each), NoDrag,
NoHeat, N = 3, dt = 1e-4, one thread. A seed run of 50 steps writes seed.bin (version 4: parcels in flight, every
site with the same release count r); legs W read it patched at tools/step_tools.decode_pop's offsets:
  W1  four parcels in flight with the IDs 9 999 999, 10 000 000, 99 999 999 and 100 000 000 (the group's last ID
      given and ID base 100 000 000); `out 3 1e-4 250 50 number 0 0 0 OUTPUT/x.bin OUTPUT/in.bin`: the snapshot of
      the first output holds the four, the exit record holds the four
  W2  the last ID given and ID base 9 999 995 - 4 r: the next two rounds of releases take 9 999 996 to 10 000 003;
      the release record holds the eight, the exit record 9 999 999 and 10 000 000
  W3  W2 at 99 999 995 - 4 r: 99 999 996 to 100 000 003
  Each leg in text and in binary. Text: every row splits on blanks into its file's columns, is as long as its wide
  layout (the ID column 20 characters) and holds its ID right-justified in that column; the IDs above. Binary: the
  ID descriptor I20, the IDs those of the text file in its order, scripts/igloo_particles.py --to-tec gives the text
  file byte for byte.
  C   IGLOO 2.3.0's files of 200 steps of deck J at 8 characters (fixtures/, make_fixture.py), continued by 200 steps
      from its population file (`run 3 1e-4 200 OUTPUT/cont.bin OUTPUT/half.bin`), exit and release records:
      C1 text: 2.3.0's bytes first, unchanged, its rows at 8 characters; then at least one row, every row after
         them as long as the wide layout, split into its columns;
      C2 binary: the header 2.3.0's with the ID descriptor I20, no other byte changed; 2.3.0's rows first,
         unchanged, then at least one; read back whole (igloo_particles.read) and converted (--to-tec): every
         converted row as long as the wide layout, split into its columns, its ID the binary row's
      C3 C2 with 2.3.0's binary exit file read-only, so that its header cannot be widened: the run stops at the
         first step (`cannot be written (status N): its header is to take this run's ID width, I20 (...)`, a
         non-zero exit), both files as they were
      C4 C3 with the release file read-only instead (the exit file, settled first, writable): the release file's
         stop, the exit file's header not widened
  R   refusals of a continuation, every file left as it was: R1 2.3.0's binary exit file with the bc descriptor I6
      (a column other than the ID's differs): `holds no exit records of this run's columns`; R2 its ID descriptor
      I9: the same; R3 a text run beside 2.3.0's binary release file: `holds release records of this run in the
      other particle-format`; R4 a binary run from 2.3.0's binary files beside its text release file: R3's
      refusal, the binary release file's header not rewritten

Usage: check.py <stepdrive>"""
import hashlib
import os
import shutil
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import igloo_particles as ipf  # noqa: E402
import inj_tools as it  # noqa: E402
import step_tools as st  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
FIX = os.path.join(HERE, "fixtures")
BOX = ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1]
STOP_RC = int(os.environ.get("IGLOO_ERROR_STOP_RC", "128"))
#: each file's columns' widths at the wide ID column (records.f90: L_EXIT_T, L_INJ_T, L_POP)
WIDE = {"outloc": [12] * 6 + [13, 13, 20, 16, 5, 13], "injection": [12] * 7 + [13, 13, 16, 16, 20, 16],
        "snapshot": [12] * 7 + [13, 13, 20, 16]}
NARROW = {k: [8 if w == 20 else w for w in v] for k, v in WIDE.items()}
FMT = {"ascii": "dat", "binary": "bin"}


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest() if os.path.isfile(p) else None


def text_rows(path, kind, label, widths=None, skip=0):
    """The data rows of a text particle file from byte skip on, as (line, ID); every row checked: split on blanks into
    the variables line's columns, as long as the layout (widths, default the wide one), its ID right-justified in its
    column. None after a FAIL."""
    widths = widths or WIDE[kind]
    data = open(path, "rb").read().decode()
    head = data.split("\n", 1)[0]
    cols = [c.strip().strip('"') for c in head.split("=", 1)[1].split(",")] if "variables" in head else []
    if "ID" not in cols or len(cols) != len(widths):
        fails.append("%s: %s has the columns %r, the layout %d" % (label, os.path.basename(path), cols, len(widths)))
        return None
    k = cols.index("ID")
    a, b = sum(widths[:k]), sum(widths[:k + 1])
    out = []
    for line in data[skip:].split("\n"):
        if not line or line.lstrip().lower().startswith(("variables", "zone")):
            continue
        toks = line.split()
        try:
            ok = len(toks) == len(cols) and len(line) == sum(widths) and line[a:b] == "%*d" % (b - a, int(toks[k]))
        except ValueError:
            ok = False
        if not ok:
            fails.append("%s: %s: a row of %d fields (the header %d) and %d characters (the layout %d): %r" %
                         (label, os.path.basename(path), len(toks), len(cols), len(line), sum(widths), line))
            return None
        out.append((line, int(toks[k])))
    return out


def id_slot(head, name):
    """The byte offset of column name's descriptor in a binary particle file's header."""
    names = [c[0] for c in head["columns"]]
    return 56 + 32 * names.index(name) + 24


def check_binary(path, txt, kind, label):
    """The binary twin of the text file txt: ID descriptor I20, the text file's IDs in its order, --to-tec = txt."""
    try:
        head, rows = ipf.read(path)
    except (OSError, ValueError) as e:
        fails.append("%s: %s does not read back (%s)" % (label, os.path.basename(path), e))
        return
    desc = dict((n, d) for n, _, d in head["columns"])
    conv = path + ".tec"
    ipf.to_tec(head, rows, conv)
    same = open(conv, "rb").read() == open(txt, "rb").read()
    ids = [int(x) for x in rows["ID"]]
    want = [i for _, i in (text_rows(txt, kind, label + " text") or [])]
    print("  %s: %s %d rows, ID descriptor %s, the text file's IDs %s, converted = text %s" %
          (label, os.path.basename(path), len(ids), desc.get("ID"), ids == want, same))
    if desc.get("ID") != "I20" or ids != want or not same:
        fails.append("%s: %s: ID descriptor %r, IDs %s the text file's, converted %s" %
                     (label, os.path.basename(path), desc.get("ID"), "=" if ids == want else "!=",
                      "=" if same else "!="))


def seed_file():
    dd = it.write_case(os.path.join(OUT, "seed"), deckJ, "the seed population")
    rc = it.leg(drv, dd, ["run", 3, 1e-4, 50, "OUTPUT/seed.bin"], "seed", threads=1, fails=fails)[0]
    p = os.path.join(dd, "OUTPUT", "seed.bin")
    return p if rc == 0 and os.path.isfile(p) else None


def patched_seed(tag, seed, live_ids, base):
    """seed.bin with its group's last ID given and ID base set to base and its first live slots given live_ids."""
    ver, _, mats, _, inj = st.decode_pop(seed, sites=True)
    last, slots = mats[0][1][0]
    live = [s for s in slots if s["time"] >= 0.0]
    b = bytearray(open(seed, "rb").read())
    struct.pack_into("<q", b, slots[0]["off"] - 12, base)
    struct.pack_into("<q", b, inj[0]["boffs"][0], base)
    for s, i in zip(live, live_ids):
        struct.pack_into("<q", b, s["off"], i)
    dst = os.path.join(OUT, tag + "-in.bin")
    open(dst, "wb").write(bytes(b))
    got = st.decode_pop(dst, sites=True)
    gl = [s["ID"] for s in got[2][0][1][0][1] if s["time"] >= 0.0][:len(live_ids)]
    if got[2][0][1][0][0] != base or got[4][0]["bases"][0] != base or gl != list(live_ids) or len(live) < len(live_ids):
        fails.append("%s: the patched file holds last ID %r, base %r, live IDs %r" % (tag, got[2][0][1][0][0],
                                                                                    got[4][0]["bases"][0], gl))
        return None
    return dst


def w_leg(tag, pop, want):
    """Leg tag in text and in binary from pop; want: {kind: IDs the file must hold}."""
    for fmt, ext in FMT.items():
        dd = it.write_case(os.path.join(OUT, "%s-%s" % (tag, fmt)), deckJ, "ID columns " + tag, fmt=fmt)
        shutil.copy(pop, os.path.join(dd, "OUTPUT", "in.bin"))
        it.leg(drv, dd, ["out", 3, 1e-4, 250, 50, "number", 0, 0, 0, "OUTPUT/x.bin", "OUTPUT/in.bin"], tag,
               threads=1, fails=fails)
    for kind, ids in want.items():
        name = {"outloc": "outloc-A", "injection": "injection-A", "snapshot": "snapshot-A-1"}[kind]
        txt = os.path.join(OUT, tag + "-ascii", "OUTPUT", name + ".dat")
        rows = text_rows(txt, kind, tag) if os.path.isfile(txt) else None
        if rows is None:
            if not os.path.isfile(txt):
                fails.append("%s: %s.dat not written" % (tag, name))
            continue
        got = set(i for _, i in rows)
        print("  %s: %s.dat %d rows, IDs %s held: %s" % (tag, name, len(rows), sorted(ids), ids <= got))
        if not ids <= got:
            fails.append("%s: %s.dat holds no row of ID(s) %r" % (tag, name, sorted(ids - got)))
        check_binary(os.path.join(OUT, tag + "-binary", "OUTPUT", name + ".bin"), txt, kind, tag)


def cont_dir(tag, fmt, files):
    """A continuation's directory: input.ini of fmt, OUTPUT/ holding half.bin and the named 2.3.0 fixtures."""
    dd = it.write_case(os.path.join(OUT, tag), deckJ, "a continuation of IGLOO 2.3.0's files", fmt=fmt)
    shutil.copy(os.path.join(FIX, "half-2.3.0.bin"), os.path.join(dd, "OUTPUT", "half.bin"))
    for f in files:
        shutil.copy(os.path.join(FIX, f.replace(".", "-2.3.0.", 1)), os.path.join(dd, "OUTPUT", f))
    return dd


def refused(tag, fmt, files, text, plant=None):
    """A continuation that must stop with text, every particle file of OUTPUT/ left as it was."""
    dd = cont_dir(tag, fmt, files)
    if plant:
        p = os.path.join(dd, "OUTPUT", plant[0])
        b = bytearray(open(p, "rb").read())
        h = ipf.read_header(bytes(b))
        o = id_slot(h, plant[1])
        b[o:o + 8] = plant[2].ljust(8).encode()
        open(p, "wb").write(bytes(b))
    before = dict((f, md5(os.path.join(dd, "OUTPUT", f))) for f in files)
    rc, out, err, _ = it.leg(drv, dd, ["run", 3, 1e-4, 200, "OUTPUT/cont.bin", "OUTPUT/half.bin"], tag, threads=1,
                             expect_rc=None)
    after = dict((f, md5(os.path.join(dd, "OUTPUT", f))) for f in files)
    print("  %s: exit %d (expected %d), payload %s, files untouched %s" % (tag, rc, STOP_RC, text in err,
                                                                        before == after))
    if rc != STOP_RC or text not in err or before != after:
        fails.append("%s: exit %d, payload %s, changed %r" % (tag, rc, text in err,
                                                             [f for f in files if before[f] != after[f]]))


deckJ = it.make_deck(os.path.join(OUT, "deck-j"), BOX)
it.rewrite_inlets(deckJ, lambda m, n, p: (401, p))

# W: the four IDs on both sides of the narrow columns' limits
seed = seed_file()
if seed:
    _, _, _, _, inj = st.decode_pop(seed, sites=True)
    counts = [s["nReleased"] for s in inj[0]["groups"][0]]
    if len(counts) != 4 or len(set(counts)) != 1:
        fails.append("seed: the sites' release counts %r (expected four equal)" % counts)
    else:
        r = counts[0]
        BIG = {9999999, 10000000, 99999999, 100000000}
        p1 = patched_seed("w1", seed, sorted(BIG), 100000000)
        if p1:
            w_leg("w1", p1, {"snapshot": BIG, "outloc": BIG})
        for tag, top in (("w2", 9999999), ("w3", 99999999)):
            p = patched_seed(tag, seed, [], top - 4 - 4 * r)
            if p:
                w_leg(tag, p, {"injection": set(range(top - 3, top + 5)), "outloc": {top, top + 1}})

# C: IGLOO 2.3.0's files continued
for fmt, ext in FMT.items():
    tag = "c-" + fmt
    names = ["outloc-A." + ext, "injection-A." + ext]
    dd = cont_dir(tag, fmt, names)
    rc = it.leg(drv, dd, ["run", 3, 1e-4, 200, "OUTPUT/cont.bin", "OUTPUT/half.bin"], tag, threads=1, fails=fails)[0]
    if rc != 0:
        continue
    for name in names:
        kind = name.split("-")[0]
        old = open(os.path.join(FIX, name.replace(".", "-2.3.0.", 1)), "rb").read()
        new = open(os.path.join(dd, "OUTPUT", name), "rb").read()
        if fmt == "ascii":
            first = text_rows(os.path.join(FIX, name.replace(".", "-2.3.0.", 1)), kind, tag + " 2.3.0",
                              widths=NARROW[kind])
            rows = text_rows(os.path.join(dd, "OUTPUT", name), kind, tag, skip=len(old))
            ok = new[:len(old)] == old and first is not None and rows is not None and len(rows) > 0
            print("  C1 %s: 2.3.0's %d bytes kept %s, its %s rows at 8 characters, %s rows at 20 after them" %
                  (name, len(old), new[:len(old)] == old, None if first is None else len(first),
                   None if rows is None else len(rows)))
            if not ok:
                fails.append("C1 %s: 2.3.0's bytes kept %s, rows after them %r" % (name, new[:len(old)] == old,
                                                                                 None if rows is None else len(rows)))
            continue
        h0 = ipf.read_header(old)
        H, R = h0["header_size"], h0["row_size"]
        o = id_slot(h0, "ID")
        want = old[:o] + b"I20".ljust(8) + old[o + 8:H]
        try:
            head, brows = ipf.read(os.path.join(dd, "OUTPUT", name))
        except (OSError, ValueError) as e:
            fails.append("C2 %s does not read back whole (%s)" % (name, e))
            continue
        conv = os.path.join(dd, "OUTPUT", name + ".tec")
        ipf.to_tec(head, brows, conv)
        trows = text_rows(conv, kind, "C2 converted " + name)
        nold = (len(old) - H) // R
        ok = (new[:H] == want and new[H:len(old)] == old[H:] and len(brows) > nold and trows is not None and
              [i for _, i in trows] == [int(x) for x in brows["ID"]])
        print("  C2 %s: header = 2.3.0's with I20 %s, 2.3.0's %d rows kept %s, %d rows after them, converted rows "
              "%s" % (name, new[:H] == want, nold, new[H:len(old)] == old[H:], len(brows) - nold,
                      None if trows is None else len(trows)))
        if not ok:
            fails.append("C2 %s: header %s, 2.3.0's rows %s, %d rows in all (2.3.0's %d), converted %s" %
                         (name, new[:H] == want, new[H:len(old)] == old[H:], len(brows), nold,
                          None if trows is None else len(trows)))

# C3, C4: one of 2.3.0's binary files read-only (the exit file, then the release file, the exit file writable): its
# header cannot be widened, the run stops at the first step, before any change: both files as they were
WIDEN = ("cannot be written (status ", "): its header is to take this run's ID width, I20 (make it writable, or move "
         "it aside under a name not yet used: the continued run then begins it anew)")
for tag, ro in (("c3-readonly", "outloc-A.bin"), ("c4-readonly-release", "injection-A.bin")):
    dd = cont_dir(tag, "binary", ["outloc-A.bin", "injection-A.bin"])
    q = os.path.join(dd, "OUTPUT", ro)
    os.chmod(q, 0o444)
    if os.access(q, os.W_OK):
        fails.append("%s: OUTPUT/%s, made read-only, is writable by this user (root?): the leg cannot plant its "
                     "obstacle" % (tag, ro))
        continue
    files = [os.path.join(dd, "OUTPUT", f) for f in ("outloc-A.bin", "injection-A.bin")]
    before = [md5(x) for x in files]
    rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 200, "OUTPUT/cont.bin", "OUTPUT/half.bin"], tag, threads=1,
                               expect_rc=None)
    said = ("IGLOO: OUTPUT/%s %s" % (ro, WIDEN[0])) in err and WIDEN[1] in err
    steps = sum(1 for ln in log if ln.startswith("STEP "))
    kept = [md5(x) == b for x, b in zip(files, before)]
    print("  %s: exit %d, the stop's text %s, steps logged %d, outloc-A.bin and injection-A.bin untouched %r" %
          (tag, rc, said, steps, kept))
    if rc == 0 or not said or steps != 0 or not all(kept):
        fails.append("%s: exit %d, the stop's text %s, steps logged %d, outloc-A.bin and injection-A.bin untouched %r"
                     % (tag.upper(), rc, said, steps, kept))

# R: what a continuation still refuses
EXITS = "holds no exit records of this run's columns"
OTHER = "holds release records of this run in the other particle-format"
refused("r1-column", "binary", ["outloc-A.bin"], EXITS, plant=("outloc-A.bin", "bc", "I6"))
refused("r2-width", "binary", ["outloc-A.bin"], EXITS, plant=("outloc-A.bin", "ID", "I9"))
refused("r3-twin-bin", "ascii", ["injection-A.dat", "injection-A.bin"], OTHER)
refused("r4-twin-txt", "binary", ["injection-A.bin", "outloc-A.bin", "injection-A.dat"], OTHER)

it.finish(fails, "step-id-width", "the ID columns 20 wide in a time-accurate run's files, IGLOO 2.3.0's files "
          "continued, the refusals")

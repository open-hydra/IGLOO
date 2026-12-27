#!/usr/bin/env python3
"""mpi-steady-rank-births: steady block mode with births (add_birth_rate) in every block over two birth passes.

    check.py <mpiexec> <numproc-flag> <blocksweep>

Deck: tools/make_box_case.py --blocks 2 (the twin --blocks 4), the materials of infrastructure/zero-group-line (A
injected from block 1's inlet, B a line with no injection group), coupling/exchange-births's input.ini with
`mollify = off`, a plane at x = 0.1 m, `time-end = 0.014` s. `blocksweep --births 2`: two passes, each birth_pass then
one birth of B in the middle cell of every block its rank owns (5 m/s, 600 K, 20 um, a mass flow per pass and block).
A birth starts on its block's rank: K = 1 (K = 3 on the twin, the births of block 1). Legs and comparisons:
tools/steady_rank.py (the IDs are in every compared file).
N  at 1 rank (no block mode) the birth of pass p in block b has ID (p - 1) nb + b (the order of the births,
   pass-major), on both decks.
W  the 2- and 4-rank legs print ` [IGLOO] block mode: births drained per pass (B): 0 <nb> <nb>`; no 1-rank leg prints it.
O  births of block 1 only (`--births-only 1`) at 2 ranks against 1 rank: sweep 2 the 1-rank sweep (a rank without
   births joins the IDs' collective); the 2-rank leg has 60 s (a rank that skips the collective waits for ever).
Ra the twin at 2 ranks, map 0,1,0,1, without the second birth_pass: rank 0's birth of block 1 in pass 2 refused,
   'births of block 1 after block 3 in one pass'.
Rb the same at 4 ranks (one block per rank): not refused, and the births' IDs differ from the 1-rank IDs.
Rc `--births 1 --births-extra-pass` at 2 ranks: the run stops, 'birth_pass was called 2 times on rank 0 and 1 on rank 1'.
I  the ID columns' width over the ranks: the twin at 1 rank and at 2 (map 0,1,1,1), `--births 1 --birth-base 9999998`,
   `plane-x = 0.025 0.1`, `time-end = 2e-3` s (every birth stops in its block, block 1's after x = 0.025 m, block 3's
   after x = 0.1 m), in text and with `particle-format = binary`, sweeps 1 to 3: rank 0's birth (block 1) has ID
   9 999 999, rank 1's (blocks 2 to 4) 10 000 000 to 10 000 002, so every file of B is at the wide ID columns (the
   largest ID over every rank above 9 999 999). B's trajectory, exit and plane files: the 2-rank file the 1-rank file
   (the text trajectories as rows, the rest byte for byte); in text every row as long as every other and as the
   1-rank file's, split on blanks into its header's columns, both ranks' IDs present; in binary the ID columns'
   descriptors I20."""
import copy
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402
import steady_rank as sr  # noqa: E402

ZG = os.path.join(sr.TESTS, "infrastructure", "zero-group-line", "INPUT")
REFUSE_A = "births of block 1 after block 3 in one pass"
REFUSE_C = "birth_pass was called 2 times on rank 0 and 1 on rank 1"
IDB = 9999998                      # leg I: the births' ID base (rank 0's birth 9 999 999, rank 1's above it)
IDW = ("trajectories", "outloc", "planes")


def case():
    c = sr.Case("steady-rank-births", "coupling/exchange-births", 2, "0,1", 1, sweeps=3, K=1, K4=3, copy=(),
                replace=(("gas-order    = 1\n", "gas-order    = 1\nmollify      = off\n"),
                         ("out-file    = S\n", "out-file    = S\nplane-x     = 0.1\n")),
                add="[IGLOO-Parameters]\ntime-end = 0.014\n", drv_args=["--births", "2"], born=("B",))
    return c


def make(c):
    def mk(dd, blocks):
        import subprocess
        subprocess.check_call([sys.executable, "-B", os.path.join(sr.TOOLS, "make_box_case.py"), os.path.join(dd, "INPUT"),
                               "--blocks", str(blocks)], stdout=subprocess.DEVNULL)
        for f in ("phase.txt", "properties.dat"):
            shutil.copy(os.path.join(ZG, f), os.path.join(dd, "INPUT", f))
    c.make = mk
    return c


def birth_ids(lg, c):
    """{block: sorted IDs} of material B's parcels of the last sweep (first row's block)."""
    out = {}
    rows, cols = sr.joined(os.path.join(lg["dir"], "OUTPUT", "trajectories-B%s.dat" % sr.sweep_tag(c.sweeps)))
    ix = cols.index("X")
    for key, rs in rows.items():
        b = int(float(rs[0].split()[ix]) / (0.15 / lg["blocks"])) + 1
        out.setdefault(b, []).append(key[2])
    return {b: sorted(v) for b, v in out.items()}


def extra(c, legs, fails, argv):
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    for tag, nb in (("b2-n1", 2), ("b4-n1", 4)):
        got = birth_ids(legs[tag], c)
        want = {b: [b, nb + b] for b in range(1, nb + 1)}
        print("  N %s: births' IDs per block %s (rule %s)" % (tag, got, want))
        if got != want:
            fails.append("N %s: IDs %s, the rule %s" % (tag, got, want))
    for tag, nb in (("b2-n1", 2), ("b2-n2", 2), ("b4-n1", 4), ("b4-n4", 4)):
        w = [l.strip() for l in legs[tag]["text"].splitlines() if "births drained per pass (B)" in l]
        want = "[IGLOO] block mode: births drained per pass (B): 0 %d %d" % (nb, nb)
        print("  W %s: %s" % (tag, w[-1] if w else "no births line"))
        if tag.endswith("-n1") and w:
            fails.append("W %s: a 1-rank run printed %r" % (tag, w[-1]))
        if not tag.endswith("-n1") and (not w or w[-1] != want):
            fails.append("W %s: %r, expected %r" % (tag, w[-1] if w else None, want))
    root = os.path.join(sr.TESTS, "mpi", "steady-rank-births", "OUTPUT", "refuse")
    o1 = sr.leg(c, mpiexec, flag, drv, "O-n1", 2, 1, None, root, extra=("--births-only", "1"))
    o2 = sr.leg(c, mpiexec, flag, drv, "O-n2", 2, 2, "0,1", root, extra=("--births-only", "1"), timeout=60)
    if o2["rc"] is None:
        fails.append("O: no end in 60 s: a rank skipped the births' collective")
    elif o1["rc"] != 0 or o2["rc"] != 0:
        fails.append("O: exit %s / %s: %s" % (o1["rc"], o2["rc"], block_run.stop_line(o2["text"])))
    else:
        bad, _, sa = sr.differing(o1, o2, 2)
        print("  O births of block 1 only, 2 ranks, sweep 2: %d of %d files differ" % (len(bad), len(sa)))
        if bad:
            fails.append("O: %r differ" % bad[:4])
    ra = sr.leg(c, mpiexec, flag, drv, "Ra-n2", 4, 2, "0,1,0,1", root, extra=("--births-no-repass",))
    na = ra["text"].count(REFUSE_A)
    print("  Ra 2 ranks on 4 blocks: exit %s, %r %d time(s)" % (ra["rc"], REFUSE_A, na))
    if na != 1:
        fails.append("Ra: %r %d times, expected once" % (REFUSE_A, na))
    rb = sr.leg(c, mpiexec, flag, drv, "Rb-n4", 4, 4, "0,1,2,3", root, extra=("--births-no-repass",))
    nr = rb["text"].count("refused")
    gb = birth_ids(rb, c) if rb["rc"] == 0 else None
    g1 = birth_ids(legs["b4-n1"], c)
    print("  Rb 4 ranks: exit %s, %d refusals, births' IDs %s against the 1-rank %s" % (rb["rc"], nr, gb, g1))
    if rb["rc"] != 0 or nr or gb == g1:
        fails.append("Rb: exit %s, %d refusals, IDs %s (1 rank %s): expected a run, no refusal, other IDs" %
                     (rb["rc"], nr, gb, g1))
    cc = sr.Case.__new__(sr.Case)
    cc.__dict__.update(c.__dict__)
    cc.drv_args = ["--births", "1"]
    rc_ = sr.leg(cc, mpiexec, flag, drv, "Rc-n2", 2, 2, "0,1", root, extra=("--births-extra-pass",))
    nc = rc_["text"].count(REFUSE_C)
    print("  Rc 2 ranks: exit %s, %r %d time(s)" % (rc_["rc"], REFUSE_C, nc))
    if rc_["rc"] == 0 or nc < 1:
        fails.append("Rc: exit %s, %r %d times" % (rc_["rc"], REFUSE_C, nc))


def text_rows(path):
    """The column names and the data rows (not the title, variables or zone lines) of a text particle file."""
    cols, rows = [], []
    for line in open(path):
        st = line.strip()
        if not st or st.upper().startswith(("TITLE", "ZONE")):
            continue
        if st.lower().startswith("variables"):
            cols = re.findall(r'"([^"]*)"', st)
            continue
        rows.append(line.rstrip("\n"))
    return cols, rows


def bin_id_descriptors(path):
    """The text descriptors of a binary particle file's ID columns (`ID`, `parent`) from its header's column records;
    a zone's lead columns (a trajectory's `parent`) carry none (`-`) and are left out."""
    data = open(path, "rb").read()
    out = []
    for name in (b"ID", b"parent"):
        rec = name.ljust(16) + b"<i8".ljust(8)
        i = data.find(rec)
        if i >= 0 and data[i + 24:i + 32].decode().strip() != "-":
            out.append(data[i + 24:i + 32].decode().strip())
    return out


def id_width(c, argv, fails):
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    root = os.path.join(sr.TESTS, "mpi", "steady-rank-births", "OUTPUT", "idw")
    for fmt in ("text", "binary"):
        e = copy.copy(c)
        e.name, e.drv_args, e.sweeps = c.name + "-idw-" + fmt, ["--births", "1", "--birth-base", str(IDB)], 3
        e.replace = tuple((o, n.replace("plane-x     = 0.1\n", "plane-x     = 0.025 0.1\n")) for o, n in c.replace)
        if fmt == "binary":
            e.replace += (("[IGLOO-IO]\n", "[IGLOO-IO]\nparticle-format = binary\n"),)
        e.add = "[IGLOO-Parameters]\ntime-end = 2e-3\n"
        a = sr.leg(e, mpiexec, flag, drv, "%s-n1" % fmt, 4, 1, None, root)
        b = sr.leg(e, mpiexec, flag, drv, "%s-n2" % fmt, 4, 2, "0,1,1,1", root)
        if a["rc"] != 0 or b["rc"] != 0 or not block_run.witness(b["text"], 2):
            fails.append("I %s: exit %s / %s: %s" % (fmt, a["rc"], b["rc"], block_run.stop_line(b["text"])))
            continue
        ext = "bin" if fmt == "binary" else "dat"
        for s in range(1, e.sweeps + 1):
            tag = sr.sweep_tag(s)
            bad, _, sa = sr.differing(a, b, s)
            mine = sorted(f for f in sa if re.match(r"(%s)-B%s\.%s$" % ("|".join(IDW), re.escape(tag), ext), f))
            print("  I %s sweep %d: B's files %s, %d particle files differ" % (fmt, s, mine, len(bad)))
            if bad or len(mine) != len(IDW):
                fails.append("I %s sweep %d: B's files %s, %r differ" % (fmt, s, mine, bad[:4]))
            for f in mine:
                pa, pb = (os.path.join(lg["dir"], "OUTPUT", f) for lg in (a, b))
                if fmt == "binary":
                    da, db = bin_id_descriptors(pa), bin_id_descriptors(pb)
                    want = ["I20", "I20"] if f.startswith("planes") else ["I20"]
                    if s == e.sweeps:
                        print("    %s: ID descriptors %s (1 rank %s)" % (f, db, da))
                    if db != want or da != want:
                        fails.append("I binary %s: the ID columns' descriptors %s (1 rank %s), %s expected" %
                                     (f, db, da, want))
                    continue
                ca, ra = text_rows(pa)
                cb, rb = text_rows(pb)
                lens = sorted(set(len(r) for r in rb))
                ix = cb.index("ID") if "ID" in cb else -1
                split = all(len(r.split()) == len(cb) for r in rb)
                ids = sorted(set(int(r.split()[ix]) for r in rb)) if split and ix >= 0 else []
                if s == e.sweeps:
                    print("    %s: %d rows, row lengths %s (1 rank %s), split into the %d columns %s, IDs %s" %
                          (f, len(rb), lens, sorted(set(len(r) for r in ra)), len(cb), split, ids))
                if len(lens) != 1 or lens != sorted(set(len(r) for r in ra)) or not split:
                    fails.append("I text %s: row lengths %s (1 rank %s), every row in the header's columns %s" %
                                 (f, lens, sorted(set(len(r) for r in ra)), split))
                elif not (IDB + 1 in ids and any(i > IDB + 1 for i in ids)):
                    fails.append("I text %s: IDs %s: rank 0's %d and an ID of rank 1's expected" % (f, ids, IDB + 1))


if __name__ == "__main__":
    argv = sys.argv[1:]
    c = make(case())
    sr.run_case(c, argv, lambda legs, fails: (extra(c, legs, fails, argv), id_width(c, argv, fails)))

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
Rc `--births 1 --births-extra-pass` at 2 ranks: the run stops, 'birth_pass was called 2 times on rank 0 and 1 on rank 1'."""
import os
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402
import steady_rank as sr  # noqa: E402

ZG = os.path.join(sr.TESTS, "infrastructure", "zero-group-line", "INPUT")
REFUSE_A = "births of block 1 after block 3 in one pass"
REFUSE_C = "birth_pass was called 2 times on rank 0 and 1 on rank 1"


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


if __name__ == "__main__":
    argv = sys.argv[1:]
    c = make(case())
    sr.run_case(c, argv, lambda legs, fails: extra(c, legs, fails, argv))

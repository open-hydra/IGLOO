#!/usr/bin/env python3
"""mpi-steady-rank-101[-ord2]: steady block mode on a straight channel of 2 blocks joined by a 101 face.

    check.py <mpiexec> <numproc-flag> <blocksweep> [--ord2]

Deck: tools/make_box_case.py --blocks 2 (the 4-block twin --blocks 4), standard/drag-stokes's input.ini (Stokes drag,
25 parcels from the inlet on block 1's face 1, uniform gas at 10 m/s along x) with every particle stream on: a plane
at x = 0.1 m, `[IGLOO-Parameters] time-end = 0.014` s (each parcel stops at x = 0.128 m, inside block 2 and inside the
twin's block 4: a snapshot of every parcel; x(t) = 10 t - 9 tau (1 - exp(-t/tau)), tau = 1.29 ms), `mollify = off`;
`--ord2`: gas-order = 2 (the partner layers handed from the driver's gas copy).
Legs (tools/steady_rank.py): 1 rank and 2 ranks (map 0,1) on the 2-block deck, 1 rank and 4 ranks (map 0,1,2,3) on
the twin, `blocksweep --gas INPUT/solfile.tec --deposits --sweeps 5`, 1 thread. Every parcel crosses each rank face
once: K = 1 on the 2-block deck, K = 3 on the twin; sweeps K + 1 to 5 against the 1-rank sweeps (the rules in
steady_rank.py), sweep K differs.
G  (gas order 1) a gas that changes, then holds: the twin at 4 ranks with `--gas-ramp 2 0.01` (sweeps 1 and 2 hand
   the gas with U times 1.02 and 1.01, the later ones the file's), 7 sweeps, against a 1-rank run of 7 sweeps on the
   file's gas: from sweep M + K + 1 = 6 on, every sweep equals the 1-rank sweep (the arrivals keep nothing of the
   earlier gases); sweep 5 differs (non-vacuity).
D  (gas order 1) rows by distance (`print-ds = 0.002` in place of `print-dcell`: the row cadence the continuation's
   last-row position, time and state carry): the 2-block legs in text and with binary particle files, from sweep K + 1
   on the 1-rank sweep's byte for byte (the hand-over rule needs a row per cell crossing: not applied).
E  (gas order 1) the Eulerian moments switched between sweeps (`blocksweep --euler-at 3 on|off`; a parcel's state
   grows or shrinks by the moments): `out-file = S` switched on from sweep 3, and `out-file = E+S` switched off from
   sweep 3, the 2-block legs with binary particle files, against the 1-rank legs with the same switches. With
   `relative-tol = absolute-tol = 1e3` (every step the largest: the moments move no step) from sweep 3 on every
   particle file and the source field the 1-rank sweep's; with the deck's 1e-11 (the moments in the error norm move
   the steps: the arrivals of sweep 3 lag, as after a change of the gas) from sweep 3 + K on, sweep 3's source values
   finite. The euler fields per cell and variable (steady_rank.compare_eul, the Eulerian tally's bound) where they
   exist and no lag runs: from the first compared sweep on (on), sweep K + 1 = 2 (off). Every leg: the hand-over line
   25 x 5 = 125, root's switch line, an euler field from sweep 3 on (on) and up to sweep 2 only (off).
O  (gas order 1) an offer to absorb and a removal posted by one rank only (`blocksweep --offer 2`: block 2's owner
   offers material A mass in the cells with i + j + k even and asks mass in the others; the other ranks post nothing),
   5 sweeps at 1 rank, at 2 ranks (map 0,1: one block per rank) and at 3 ranks (map 0,1: a rank with no block), time
   limit 180 s. Every leg ends; root prints per sweep and block the absorbed, removed and held mass (OFFERSUM). An
   offer acts through the held mass of the sweep before, which in block 2 lags by the hand-over: from sweep 2 on,
   block 1's sums of a multi-rank sweep s are the 1-rank sweep s's, block 2's the 1-rank sweep s - 1's (sweep 1: none
   held there), and so are the particle files (block 1 has no offer: its rows repeat), bit for bit at one thread (the
   same parcel states summed in the same order). Non-vacuity: at 1 rank nothing absorbed or removed in sweep 1,
   both in sweeps 2 to 5, block 2's sums of sweeps 2 and 3 differ.
F  (gas order 1) an offer and a removal in another rank's block refused (`blocksweep --foreign-offer`: each rank
   posts material A in cell (1,1,1) of the first block another rank owns, a valid material, cell and mass), 1 sweep at
   2 ranks (map 0,1) and at 3 ranks (map 0,1: rank 2 owns none): every rank prints both refusals 'block b belongs to
   rank r' and nothing posted (no offer or removal array, the flag false); the run ends.
--ord2 adds R and A, O's rules at gas order 2 with one kind posted (`--offer-kind remove`, then `offer`): material A
   only removed from, then only offered to. A rank that posted nothing must track the parcels by geometry cell as
   the posting rank does (the flag of that kind agreed): its block 1 rows and held mass are the 1-rank ones.
--ord2 adds P (the partner check in solve): the 2-block deck at 2 ranks with --no-partner stops on every rank with
'was never handed (set_partner_face)', no rank past the first solve."""
import copy
import math
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402
import steady_rank as sr  # noqa: E402

NEVER = "was never handed (set_partner_face)"


def case(order):
    return sr.Case("steady-rank-101", "standard/drag-stokes", 2, "0,1", order, sweeps=5, K=1, K4=3,
                   replace=(("gas-order    = 1\n", "gas-order    = %d\nmollify      = off\n" % order),
                            ("out-file    = S\n", "out-file    = S\nplane-x     = 0.1\n")),
                   add="[IGLOO-Parameters]\ntime-end = 0.014\n", folder="steady-rank-101")


def partner(legs, fails, argv):
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    c = case(2)
    dd = os.path.join(sr.TESTS, "mpi", "steady-rank-101", "OUTPUT", "steady-rank-101-ord2", "no-partner")
    sr.make_deck(dd, c, 2)
    rc, text = block_run.launch(mpiexec, flag, 2, [drv, "--owner", "0,1", "--gas", "INPUT/solfile.tec", "--no-partner",
                                                   "--sweeps", "1"], dd, "run", timeout=sr.TIMEOUT)
    n = text.count(NEVER)
    print("  P no-partner at 2 ranks: exit %s, witness %s, %r %d times, source field written %s" %
          (rc, block_run.witness(text, 2), NEVER, n, os.path.isfile(os.path.join(dd, "OUTPUT", "source.tec"))))
    if rc == 0 or not isinstance(rc, int) or n < 1 or not block_run.witness(text, 2) or \
            os.path.isfile(os.path.join(dd, "OUTPUT", "source.tec")):
        fails.append("P no-partner: exit %s, %r %d times, source field %s" %
                     (rc, NEVER, n, os.path.isfile(os.path.join(dd, "OUTPUT", "source.tec"))))


OFFER = re.compile(r"^ OFFERSUM (\d+) (\d+) (.*)$", re.M)


def offer_sums(text):
    """{(sweep, block): [absorbed, removed, held] or None}: root's OFFERSUM lines."""
    return {(int(s), int(b)): (None if r.strip() == "none" else [float(x) for x in r.split()])
            for s, b, r in OFFER.findall(text)}


def shifted(a, b, s, tmp):
    """Leg b's particle files of sweep s against leg a's of sweep s - 1 (sr.differing on links named as sweep s)."""
    for p, lg, sw in ((os.path.join(tmp, "a"), a, s - 1), (os.path.join(tmp, "b"), b, s)):
        shutil.rmtree(p, ignore_errors=True)
        os.makedirs(os.path.join(p, "OUTPUT"))
        for f in sr.streams(lg["dir"], sw):
            m = sr.STREAM.match(f)
            name = "%s-%s%s.%s" % (m.group("kind"), m.group("mat"), sr.sweep_tag(s), m.group("ext"))
            os.symlink(os.path.join(lg["dir"], "OUTPUT", f), os.path.join(p, "OUTPUT", name))
    return sr.differing(dict(dir=os.path.join(tmp, "a")), dict(dir=os.path.join(tmp, "b")), s)


def offers(fails, argv, sweeps=5, order=1, kind="both", lab="O"):
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    c = copy.copy(case(order))
    c.name, c.k_rule, c.sweeps = "steady-rank-101-%s-%d" % (kind, order), False, sweeps
    root = os.path.join(sr.TESTS, "mpi", "steady-rank-101", "OUTPUT", c.name)
    ext = ("--offer", "2", "--offer-kind", kind)
    one = sr.leg(c, mpiexec, flag, drv, "b2-n1", 2, 1, None, root, extra=ext, timeout=180)
    legs = [sr.leg(c, mpiexec, flag, drv, "b2-n%d" % n, 2, n, "0,1", root, extra=ext, timeout=180) for n in (2, 3)]
    blk = [(s, b) for s in range(1, sweeps + 1) for b in (1, 2)]
    sums, own = {}, []
    for lg in [one] + legs:
        sums[lg["tag"]] = offer_sums(lg["text"])
        npost = lg["text"].count("offers and removals in block 2:")
        got = sum(1 for k in blk if sums[lg["tag"]].get(k) is not None)
        print("  %s %s: exit %s, witness %s, posted by %d rank(s), %d of %d OFFERSUM lines with values" %
              (lab, lg["tag"], lg["rc"], block_run.witness(lg["text"], lg["nranks"]), npost, got, len(blk)))
        if lg["rc"] != 0 or not block_run.witness(lg["text"], lg["nranks"]) or npost != 1 or got != len(blk):
            own.append("%s %s: exit %s, posted by %d, %d of %d OFFERSUM lines: %s" %
                       (lab, lg["tag"], lg["rc"], npost, got, len(blk), block_run.stop_line(lg["text"])))
    if own:
        fails.extend(own)
        return
    o = sums["b2-n1"]
    for s_ in range(1, sweeps + 1):
        a_, r_, h_ = o[(s_, 2)]
        print("  %s 1 rank sweep %d block 2: absorbed %.6e, removed %.6e, held %.6e; block 1 held %.6e" %
              (lab, s_, a_, r_, h_, o[(s_, 1)][2]))
        want = s_ >= 2
        if (a_ > 0) != (want and kind != "remove") or (r_ > 0) != (want and kind != "offer") or \
                not (h_ > 0 and o[(s_, 1)][2] > 0):
            fails.append("%s 1 rank sweep %d: absorbed %r, removed %r, held %r / %r" %
                         (lab, s_, a_, r_, h_, o[(s_, 1)][2]))
    if o[(2, 2)] == o[(3, 2)]:
        fails.append("%s 1 rank: block 2's sums of sweeps 2 and 3 equal (the held mass moves nothing)" % lab)
    tmp = os.path.join(root, "shifted")
    for lg in legs:
        m = sums[lg["tag"]]
        if m[(1, 2)] != [0.0, 0.0, 0.0]:
            fails.append("%s %s sweep 1 block 2: %r, nothing held expected" % (lab, lg["tag"], m[(1, 2)]))
        for s_ in range(2, sweeps + 1):
            for b_, ref in ((1, o[(s_, 1)]), (2, o[(s_ - 1, 2)])):
                if m[(s_, b_)] != ref:
                    fails.append("%s %s sweep %d block %d: %r against 1-rank %r" %
                                 (lab, lg["tag"], s_, b_, m[(s_, b_)], ref))
            bad, _, sa = shifted(one, lg, s_, tmp)
            print("  %s %s sweep %d: %d particle files against the 1-rank sweep %d, %d differ %s" %
                  (lab, lg["tag"], s_, len(sa), s_ - 1, len(bad), bad[:4]))
            if bad or not sa:
                fails.append("%s %s sweep %d: particle files %r differ from the 1-rank sweep %d" %
                             (lab, lg["tag"], s_, bad[:4], s_ - 1))
    shutil.rmtree(tmp, ignore_errors=True)


FOREIGN = re.compile(r"\[blocksweep\] rank (\d+): (offer|removal) in block (\d+): (.*)$", re.M)
POSTED = re.compile(r"\[blocksweep\] rank (\d+): posted after the refusals: ([TF]) ([TF]) ([TF])", re.M)


def foreign(fails, argv):
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    c = copy.copy(case(1))
    c.name, c.k_rule, c.sweeps = "steady-rank-101-foreign", False, 1
    root = os.path.join(sr.TESTS, "mpi", "steady-rank-101", "OUTPUT", c.name)
    own = [0, 1]
    for n in (2, 3):
        lg = sr.leg(c, mpiexec, flag, drv, "b2-n%d" % n, 2, n, "0,1", root, extra=("--foreign-offer",), timeout=180)
        got = {(int(r), k): (int(b), w.strip()) for r, k, b, w in FOREIGN.findall(lg["text"])}
        posted = {int(r): (a, q, f) for r, a, q, f in POSTED.findall(lg["text"])}
        bad = []
        for r in range(n):
            b = next(x + 1 for x in range(len(own)) if own[x] != r)
            want = (b, "block %d belongs to rank %d" % (b, own[b - 1]))
            for k in ("offer", "removal"):
                if got.get((r, k)) != want:
                    bad.append("rank %d %s: %r, %r expected" % (r, k, got.get((r, k)), want))
            if posted.get(r) != ("F", "F", "F"):
                bad.append("rank %d posted after the refusals: %r" % (r, posted.get(r)))
        print("  F %d ranks: exit %s, witness %s, %d refusal lines, %d posted lines, %d off the rule" %
              (n, lg["rc"], block_run.witness(lg["text"], n), len(got), len(posted), len(bad)))
        if lg["rc"] != 0 or not block_run.witness(lg["text"], n) or bad:
            fails.append("F %d ranks: exit %s: %s" % (n, lg["rc"], bad[:3] or block_run.stop_line(lg["text"])))


def by_distance(fails, argv):
    c = copy.copy(case(1))
    c.name = "steady-rank-101-ds"
    c.k_rule = False
    c.replace = c.replace + (("print-dcell = 1\n", "print-ds = 0.002\n"),)
    sr.pair_legs(c, argv, fails, "D")


def euler_switch(fails, argv, at=3):
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    for tol in ("loose", "deck"):
        for name, outf, onoff in (("on", "S", "on"), ("off", "E+S", "off")):
            c = copy.copy(case(1))
            c.name = "steady-rank-101-euler-%s-%s" % (name, tol)
            c.k_rule = False
            rep = (("[IGLOO-IO]\n", "[IGLOO-IO]\nparticle-format = binary\n"),)
            if outf != "S":
                rep += (("out-file    = S\n", "out-file    = %s\n" % outf),)
            if tol == "loose":
                rep += (("relative-tol = 1e-11\n", "relative-tol = 1e3\n"),
                        ("absolute-tol = 1e-11\n", "absolute-tol = 1e3\n"))
            c.replace = c.replace + rep
            root = os.path.join(sr.TESTS, "mpi", "steady-rank-101", "OUTPUT", c.name)
            ext = ("--euler-at", str(at), onoff)
            a = sr.leg(c, mpiexec, flag, drv, "b2-n1", 2, 1, None, root, extra=ext)
            b = sr.leg(c, mpiexec, flag, drv, "b2-n2", 2, 2, "0,1", root, extra=ext)
            lab = "E %s %s" % (name, tol)
            if a["rc"] != 0 or b["rc"] != 0:
                fails.append("%s: exit %s / %s: %s" % (lab, a["rc"], b["rc"], block_run.stop_line(b["text"])))
                continue
            line = " [blocksweep] sweep %d: Eulerian moments %s" % (at, "T" if onoff == "on" else "F")
            hv = sr.WITNESS.findall(b["text"])
            h = int(hv[-1][0]) if hv else -1
            print("  %s: switch line %s / %s, handed over %d (25 parcels x %d sweeps: %d)" %
                  (lab, line in a["text"], line in b["text"], h, c.sweeps, 25 * c.sweeps))
            if line not in a["text"] or line not in b["text"] or h != 25 * c.sweeps:
                fails.append("%s: switch line %s / %s, handed over %d, %d expected" %
                             (lab, line in a["text"], line in b["text"], h, 25 * c.sweeps))
            first = at if tol == "loose" else at + c.K
            neul = 0
            for s_ in range(1, c.sweeps + 1):
                eul = sorted(f for f in os.listdir(os.path.join(a["dir"], "OUTPUT"))
                             if re.match(r"euler\d+%s\.tec$" % re.escape(sr.sweep_tag(s_)), f))
                bad, _, sa = sr.differing(a, b, s_)
                nbin = sum(1 for f in sa if f.endswith(".bin"))
                print("  %s sweep %d: %d binary particle files, %d differ %s; euler fields %s" %
                      (lab, s_, nbin, len(bad), bad[:4], eul))
                want = (s_ >= at) == (onoff == "on")
                if bool(eul) != want:
                    fails.append("%s sweep %d: euler fields %r, %s expected" %
                                 (lab, s_, eul, "some" if want else "none"))
                if s_ >= first:
                    if bad or not nbin:
                        fails.append("%s sweep %d: %d binary files, %r differ from the 1-rank sweep" %
                                     (lab, s_, nbin, bad[:4]))
                    sr.compare_tec(c, a, b, s_, lab, fails)
                    neul += sr.compare_eul(c, a, b, s_, lab, fails)
                elif s_ >= at:
                    tb, _ = sr.tec_cells(os.path.join(b["dir"], "OUTPUT", "source%s.tec" % sr.sweep_tag(s_)))
                    nf = sum(1 for v in tb.values() if not math.isfinite(float(v)))
                    print("  %s sweep %d (the switch's lag): source.tec %d values, %d not finite" %
                          (lab, s_, len(tb), nf))
                    if nf or not tb:
                        fails.append("%s sweep %d: %d source values not finite of %d" % (lab, s_, nf, len(tb)))
                elif s_ > c.K:
                    neul += sr.compare_eul(c, a, b, s_, lab, fails)
            want = c.sweeps - first + 1 if onoff == "on" else at - 1 - c.K
            print("  %s: euler fields compared in %d sweeps (%d expected)" % (lab, neul, want))
            if neul != want:
                fails.append("%s: euler fields compared in %d sweeps, %d expected" % (lab, neul, want))


def ramp(legs, fails, argv):
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    c = copy.copy(case(1))
    c.sweeps = 7
    root = os.path.join(sr.TESTS, "mpi", "steady-rank-101", "OUTPUT", "steady-rank-101", "ramp")
    a = sr.leg(c, mpiexec, flag, drv, "held-n1", 4, 1, None, root)
    b = sr.leg(c, mpiexec, flag, drv, "ramp-n4", 4, 4, "0,1,2,3", root, extra=("--gas-ramp", "2", "0.01"))
    for lg in (a, b):
        if lg["rc"] != 0:
            fails.append("G %s: exit %s: %s" % (lg["tag"], lg["rc"], block_run.stop_line(lg["text"])))
            return
    nramp = b["text"].count(": gas U times ")
    for s_ in range(5, 8):
        bad, _, sa = sr.differing(a, b, s_)
        print("  G sweep %d: %d of %d particle files differ from the 1-rank sweep on the held gas" % (s_, len(bad), len(sa)))
        if s_ == 5 and not bad:
            fails.append("G sweep 5 equals the held 1-rank sweep: the ramp reached nothing")
        if s_ >= 6:
            if bad:
                fails.append("G sweep %d: %r differ from the held 1-rank sweep" % (s_, bad[:4]))
            sr.compare_tec(c, a, b, s_, "G", fails)
    print("  G: %d ramp lines (sweeps 1 and 2)" % nramp)
    if nramp != 2:
        fails.append("G: %d ramp lines, expected 2" % nramp)


if __name__ == "__main__":
    ord2 = "--ord2" in sys.argv
    argv = [a for a in sys.argv[1:] if a != "--ord2"]
    c = case(2 if ord2 else 1)
    if ord2:
        c.name = "steady-rank-101-ord2"
    sr.run_case(c, argv, (lambda legs, fails: (partner(legs, fails, argv),
                                               offers(fails, argv, order=2, kind="remove", lab="R"),
                                               offers(fails, argv, order=2, kind="offer", lab="A"))) if ord2 else
                (lambda legs, fails: (ramp(legs, fails, argv), by_distance(fails, argv),
                                      euler_switch(fails, argv), offers(fails, argv), foreign(fails, argv))))

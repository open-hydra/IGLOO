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
--ord2 adds P (the partner check in solve): the 2-block deck at 2 ranks with --no-partner stops on every rank with
'was never handed (set_partner_face)', no rank past the first solve."""
import copy
import os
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


def by_distance(fails, argv):
    c = copy.copy(case(1))
    c.name = "steady-rank-101-ds"
    c.k_rule = False
    c.replace = c.replace + (("print-dcell = 1\n", "print-ds = 0.002\n"),)
    sr.pair_legs(c, argv, fails, "D")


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
    sr.run_case(c, argv, (lambda legs, fails: partner(legs, fails, argv)) if ord2 else
                (lambda legs, fails: (ramp(legs, fails, argv), by_distance(fails, argv))))

#!/usr/bin/env python3
"""mpi-steady-rank-tee: steady block mode at gas order 2 on a face met by two blocks of other ranks.

    check.py <mpiexec> <numproc-flag> <blocksweep>

Deck: tools/block_run.lattice_deck's tee (block 1, 4 x 8 x 4 cells of 0.01 m, has blocks 2 (rows 1-3) and 3 (rows
4-8) behind its face 2; 2 and 3 meet at y = 0.03 m), its gas different in every cell, a 401 inlet on block 1's face 1;
standard/drag-stokes's input.ini at gas order 2, `mollify = off`. Every leg `blocksweep --gas INPUT/solfile.tec
--deposits --poison --sweeps N` (the gas of the blocks another rank owns 1e30 after each reset_state), 1 thread.
Legs (tools/steady_rank.py, its rules): 1 rank and 3 ranks (map 0,1,2: K = K3), and 2 ranks (map 0,1,1: K = K2);
every sweep from K + 1 on the 1-rank sweep.
G  a gas that changes between sweeps: the 3-rank map with `--gas-ramp 1 0.02` (sweep 1 hands the gas with U times
   1.02, the later ones the file's), M + K3 + 2 sweeps, against a 1-rank run on the file's gas: from sweep M + K3 + 1
   on every particle file and the source field the 1-rank sweep's; sweep M + K3 differs."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402
import steady_rank as sr  # noqa: E402

K3, K2 = 2, 1


def case():
    return sr.Case("steady-rank-tee", "standard/drag-stokes", 3, "0,1,2", 2, sweeps=K3 + 2, K=K3, K4=0,
                   replace=(("gas-order    = 1\n", "gas-order    = 2\nmollify      = off\n"),),
                   make=lambda dd, blocks: block_run.lattice_deck(dd, "", block_run.TEE, inlet=True),
                   drv_args=("--poison",), k_rule=False, folder="steady-rank-tee")


def more(legs, fails, argv):
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    c = case()
    root = os.path.join(sr.TESTS, "mpi", "steady-rank-tee", "OUTPUT", "steady-rank-tee")
    a = legs["b3-n1"]
    b = sr.leg(c, mpiexec, flag, drv, "b3-n2", 3, 2, "0,1,1", root)
    if a["rc"] != 0 or b["rc"] != 0 or not block_run.witness(b["text"], 2):
        fails.append("2 ranks: exit %s / %s: %s" % (a["rc"], b["rc"], block_run.stop_line(b["text"])))
    else:
        sr.compare(c, a, b, K2, fails)
    M = 1
    c.sweeps = M + K3 + 2
    rr = os.path.join(sr.TESTS, "mpi", "steady-rank-tee", "OUTPUT", "steady-rank-tee", "ramp")
    a = sr.leg(c, mpiexec, flag, drv, "held-n1", 3, 1, None, rr)
    b = sr.leg(c, mpiexec, flag, drv, "ramp-n3", 3, 3, "0,1,2", rr, extra=("--gas-ramp", str(M), "0.02"))
    for lg in (a, b):
        if lg["rc"] != 0:
            fails.append("G %s: exit %s: %s" % (lg["tag"], lg["rc"], block_run.stop_line(lg["text"])))
            return
    for s in range(M + K3, c.sweeps + 1):
        bad, _, sa = sr.differing(a, b, s)
        print("  G sweep %d: %d of %d particle files differ from the 1-rank sweep on the held gas" % (s, len(bad),
                                                                                                  len(sa)))
        if s == M + K3 and not bad:
            fails.append("G sweep %d equals the held 1-rank sweep: the change of the gas reached nothing" % s)
        if s > M + K3:
            if bad or not sa:
                fails.append("G sweep %d: %r differ from the held 1-rank sweep (%d files)" % (s, bad[:4], len(sa)))
            sr.compare_tec(c, a, b, s, "G", fails)
    nramp = b["text"].count(": gas U times ")
    print("  G: %d ramp lines" % nramp)
    if nramp != M:
        fails.append("G: %d ramp lines, expected %d" % (nramp, M))


if __name__ == "__main__":
    argv = sys.argv[1:]
    sr.run_case(case(), argv, lambda legs, fails: more(legs, fails, argv), pairs=("own",))

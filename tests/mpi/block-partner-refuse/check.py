#!/usr/bin/env python3
"""mpi-partner-refuse: what the partner layers of gas order 2 refuse in block mode.

    check.py <mpiexec> <numproc-flag> <blocksweep>

A 2-block box at gas order 2 (tools/make_box_case.py --blocks 2, drag-stokes's input.ini with gas-order = 2), map
0,1, 2 ranks x 1 thread. `blocksweep --bad-partner KIND` sets up, then makes one set_partner_face call on its first
rank face with one argument out of range and the others valid:
  P-block        block beyond the mesh                 'the block is not in the mesh'
  P-owner        a block another rank owns             'a block another rank owns'
  P-face         face 7                                'face 1-6, layer 1 or 2'
  P-layer        layer 3                               'face 1-6, layer 1 or 2'
  P-species      density of one species more           'density does not hold the gas's species count'
  P-vcomp        velocity of 4 components              'velocity does not hold 3 components'
  P-density, P-velocity, P-temperature, P-mil, P-kl, P-gam, P-R
                 that array one cell longer than the face along m  '<array> is not the face's cell range'
  P-density-n ... P-R-n  the same, one cell longer along n
each run: the rank witness, every rank's set-up done, a non-zero exit, the message, and no rank returning from the
call. The partner check (`blocksweep --gas INPUT/solfile.tec --partner-check`):
  C-none         no layer handed (--no-partner): '... was never handed (set_partner_face)'
  C-reset        the layers handed and checked, then reset_state(gas) again and the check with none handed
                 (--reset-again): the first check passes on both ranks, the second stops with the same message
The coverage at set-up (`--setup-only`), on block_run.split_face_deck (block 1's face 2 split between blocks 2 and 3):
  S-split        map 0,1,2 at 3 ranks: one verdict on every rank: the rank whose block reads the cell names it,
                 every rank stops inside set-up ('ABORT: ... beyond the two layers at the shared face' at least
                 once, no rank's set-up done)
  S-one          map 0,1,1 at 2 ranks (both blocks behind the face on one rank): set up, exit 0
Every run within 120 s."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TIMEOUT = 120
EXT = "is not the face's cell range"
LEGS = (("block", "the block is not in the mesh"), ("owner", "a block another rank owns"),
        ("face", "face 1-6, layer 1 or 2"), ("layer", "face 1-6, layer 1 or 2"),
        ("species", "density does not hold the gas's species count"),
        ("vcomp", "velocity does not hold 3 components"),
        ("density", "density " + EXT), ("velocity", "velocity " + EXT), ("temperature", "temperature " + EXT),
        ("mil", "mil " + EXT), ("kl", "kl " + EXT), ("gam", "gam " + EXT), ("R", "R " + EXT),
        ("density-n", "density " + EXT), ("velocity-n", "velocity " + EXT), ("temperature-n", "temperature " + EXT),
        ("mil-n", "mil " + EXT), ("kl-n", "kl " + EXT), ("gam-n", "gam " + EXT), ("R-n", "R " + EXT))
NEVER = "was never handed (set_partner_face)"
BEYOND = "beyond the two layers at the shared face"
ABORT = "ABORT: IGLOO: block mode, gas order 2: a ghost node reads a cell of another rank's block " + BEYOND


def found(msg, text):
    return "found" if msg in text else "NOT found"


def run(mpiexec, flag, n, cmd, dd):
    rc, text = block_run.launch(mpiexec, flag, n, cmd, dd, "run", timeout=TIMEOUT)
    return ("none (not ended within %d s)" % TIMEOUT if rc is None else rc), text


def main():
    mpiexec, flag, exe = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    ini = open(os.path.join(block_run.TESTS, "standard", "drag-stokes", "input.ini")).read()
    assert ini.count("gas-order    = 1\n") == 1
    ini = ini.replace("gas-order    = 1\n", "gas-order    = 2\n")
    fails = []
    for kind, msg in LEGS:
        dd = os.path.join(HERE, "OUTPUT", kind)
        block_run.box_deck(dd, ["--blocks", "2"], ini)
        rc, text = run(mpiexec, flag, 2, [exe, "--owner", "0,1", "--bad-partner", kind], dd)
        ndone, nret = text.count(": set-up done"), text.count(": set_partner_face %s returned" % kind)
        ok = isinstance(rc, int) and rc != 0 and msg in text and block_run.witness(text, 2) and ndone == 2 and nret == 0
        print("  P-%s: exit %s, witness %s, %d ranks set up, %d returned, %r %s" %
              (kind, rc, block_run.witness(text, 2), ndone, nret, msg, found(msg, text)))
        if not ok:
            fails.append("P-%s: exit %s, %d ranks set up, %d returned, %r %s" % (kind, rc, ndone, nret, msg,
                                                                              found(msg, text)))
    for tag, extra in (("none", ["--no-partner"]), ("reset", ["--reset-again"])):
        dd = os.path.join(HERE, "OUTPUT", "check-" + tag)
        block_run.box_deck(dd, ["--blocks", "2"], ini)
        rc, text = run(mpiexec, flag, 2, [exe, "--owner", "0,1", "--gas", "INPUT/solfile.tec", "--partner-check"]
                       + extra, dd)
        passed = text.count(": partner check passed")
        after = text.count(": partner check after a second reset returned")
        ok = isinstance(rc, int) and rc != 0 and NEVER in text and block_run.witness(text, 2) and after == 0 and \
            passed == (2 if tag == "reset" else 0)
        print("  C-%s: exit %s, witness %s, first check passed on %d ranks, %d returned after the second reset, %r %s"
              % (tag, rc, block_run.witness(text, 2), passed, after, NEVER, found(NEVER, text)))
        if not ok:
            fails.append("C-%s: exit %s, first check passed on %d ranks, %d returned, %r %s" %
                         (tag, rc, passed, after, NEVER, found(NEVER, text)))
    for tag, n, owner in (("split", 3, "0,1,2"), ("one", 2, "0,1,1")):
        dd = os.path.join(HERE, "OUTPUT", "split-" + tag)
        block_run.split_face_deck(dd, ini)
        rc, text = run(mpiexec, flag, n, [exe, "--owner", owner, "--setup-only"], dd)
        ndone = text.count(": set-up done")
        nab = text.count(ABORT)
        if tag == "split":
            ok = isinstance(rc, int) and rc != 0 and nab >= 1 and ndone == 0
        else:
            ok = rc == 0 and BEYOND not in text and ndone == n
        print("  S-%s: map %s at %d ranks: exit %s, witness %s, %d ranks set up, the stop on %d of %d ranks, %r %s" %
              (tag, owner, n, rc, block_run.witness(text, n), ndone, nab, n, BEYOND, found(BEYOND, text)))
        if not ok or not block_run.witness(text, n):
            fails.append("S-%s: map %s: exit %s, %d ranks set up, the stop on %d ranks, %r %s" %
                         (tag, owner, rc, ndone, nab, BEYOND, found(BEYOND, text)))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] mpi-partner-refuse: each argument of set_partner_face out of range, layers never handed or not "
          "handed after a reset, and a face split across ranks beyond the two layers are refused")


if __name__ == "__main__":
    main()

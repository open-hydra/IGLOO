#!/usr/bin/env python3
"""ta-refuse-inside: what time-accurate block mode refuses, at 2 ranks x 1 thread under the map 0,1, on
tools/ta_rank.py's 101 deck.

    check.py <mpiexec> <numproc-flag> <stepdrive>

  R-next  `refuse-inside next`: a 2-stage step begun, its first stage taken, then next_step: 'IGLOO: block mode: next_step inside a step'
  R-tau   `refuse-inside tau`: the same, then relaxation_time: 'IGLOO: block mode: relaxation_time inside a step'
  R-zero  the gas-order-2 deck without the partner layers (`--no-partner`), one step:
          'was never handed (set_partner_face)'
each: the rank witness, a non-zero exit, the message; R-next and R-tau: the step was begun (BEGUN) and the call did
not return (no RETURNED line)."""
import os
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402
import ta_rank  # noqa: E402

LEGS = (("R-next", 1, ["refuse-inside", "next"], "IGLOO: block mode: next_step inside a step", True),
        ("R-tau", 1, ["refuse-inside", "tau"], "IGLOO: block mode: relaxation_time inside a step", True),
        ("R-zero", 2, ["--no-partner", "run", "1", "1e-4", "1", "OUTPUT/z.bin"], "was never handed (set_partner_face)",
         False))


def main():
    mpiexec, flag, drv = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    root = os.path.join(os.getcwd(), "OUTPUT")
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root)
    fails = []
    for tag, order, args, msg, begun in LEGS:
        case = ta_rank.named("ta-rank-101" + ("-ord2" if order == 2 else ""))
        dd = os.path.join(root, tag)
        ta_rank.make_deck(dd, case, case.blocks)
        rc, text = block_run.launch(mpiexec, flag, 2, [drv, "--owner", "0,1"] + args, dd, "run")
        log = ta_rank.read(os.path.join(dd, "OUTPUT", "step-log.txt"))
        b = "BEGUN" in log
        r = any(l.startswith("RETURNED") for l in log)
        print("  %s: exit %d, witness %s, %r %s, begun %s, returned %s" % (tag, rc, block_run.witness(text, 2), msg,
                                                                          "found" if msg in text else "NOT found",
                                                                          b, r))
        if rc == 0 or not block_run.witness(text, 2) or msg not in text or (begun and (not b or r)):
            fails.append("%s: exit %d, %r %s, begun %s, returned %s" % (tag, rc, msg, "found" if msg in text
                                                                        else "not found", b, r))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] ta-refuse-inside: the offer and the drag time inside a step, and a step without the partner layers, "
          "are refused in block mode")


if __name__ == "__main__":
    main()

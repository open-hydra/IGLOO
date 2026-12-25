#!/usr/bin/env python3
"""mpi-block-pin: under an owner map the pinning stays replicated: every rank holds every block's pinned parcels,
bit for bit those of the run on one rank.

    check.py <mpiexec> <numproc-flag> <blocksweep>

`blocksweep --dump-pin` writes, per rank, every inflow cell's mdotGas and uGasFace, every group's nInjected and
lastID and every pinned parcel's ID, iInj and pInj, vInj, dInj, tpInj, mdotInj, rngState, the reals as hex words.
Decks (each at 1 rank without a map, then at 2 ranks x 1 thread with the map given):
  mpi/consistency-psd        (psd-table: 1 block, a tabulated law)  map 1 (rank 0 owns no block)
  inlet403                   (make_box_case.py --blocks 2 --inlet-code 403)  map 0,1
  pin-401-mdotmax            (make_box_case.py --blocks 2 --shear 0.5: every inlet cell its own gas velocity, all
                              three components non-zero; [IGLOO-Numerics] mdot-max = MDOTMAX g/s, so that every
                              inlet cell's NpMin exceeds 1 and the pin count follows block 1's mdotGas)  map 0,1, and
                              map 1,0 (its inlet block on rank 1)
  P1  every run exits 0; the 2-rank runs report their ranks
  P2  every rank's dump of a 2-rank run equals the 1-rank dump, line by line
  P3  pin-401-mdotmax pins at least two parcels in every inlet cell (the mdot-max branch acts there; otherwise the
      deck could not see a rank that pins from a gas it does not own)
  P4  (smoke) the generator's block-mode decks set up at one rank: --blocks 3, --blocks 4, --periodic-x, 403
  P5  coupling/step-stage-gas (time-accurate, 2 blocks, its parcels from a population file, no inlet), maps 0,1 and
      1,0: each parcel of the 1-rank dump is held by exactly one rank of the 2-rank run, the rank that owns its block,
      its line bit for bit the 1-rank line but the injection position (a population parcel has none) (none twice,
      none lost); every group's lastID that of the 1-rank dump"""
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
MDOTMAX = 0.25                      # g/s: krho' 0.515 x mdotGas >= 1.48e-3 kg/s per inlet cell (U >= 12.35 m/s)
DRAG = os.path.join(block_run.TESTS, "standard", "drag-stokes", "input.ini")


def decks(out):
    ini = open(DRAG).read()
    yield "consistency-psd", "1", lambda dd: block_run.case_deck(dd, os.path.join("mpi", "consistency-psd"))
    yield "inlet403", "0,1", lambda dd: block_run.box_deck(dd, ["--blocks", "2", "--inlet-code", "403"], ini)
    mx = ini.replace("[IGLOO-Numerics]\n", "[IGLOO-Numerics]\nmdot-max     = %g\n" % MDOTMAX, 1)
    for owner in ("0,1", "1,0"):
        yield "pin-401-mdotmax" + ("" if owner == "0,1" else "-map10"), owner, \
            lambda dd: block_run.box_deck(dd, ["--blocks", "2", "--shear", "0.5"], mx)


def groups(path):
    return [l.split() for l in open(path) if l.startswith("group")]


def ta_key(line):
    """A time-accurate dump line without its injection position (pInj: a population parcel has none), as a key."""
    w = line.split()
    return " ".join(w[:5] + w[8:])


def ta_leg(mpiexec, flag, exe, fails):
    one = os.path.join(HERE, "OUTPUT", "step-stage-gas", "n1")
    block_run.case_deck(one, os.path.join("coupling", "step-stage-gas"))
    rc1, t1 = block_run.launch(mpiexec, flag, 0, [exe, "--dump-pin"], one, "run")
    if rc1 != 0:
        fails.append("P5: step-stage-gas: exit %d at 1 rank: %s" % (rc1, t1.strip().split("\n")[-1][:200]))
        return
    ref = [l.rstrip("\n") for l in open(os.path.join(one, "OUTPUT", "pin-dump.rank0.txt"))]
    rp = [ta_key(l) for l in ref if not l.startswith(("group", "inflow"))]
    rl = [x for x in (l.split() for l in ref) if x[0] == "group"]
    for owner in ("0,1", "1,0"):
        own = [int(r) for r in owner.split(",")]
        two = os.path.join(HERE, "OUTPUT", "step-stage-gas", "n2-" + owner.replace(",", ""))
        block_run.case_deck(two, os.path.join("coupling", "step-stage-gas"))
        rc2, t2 = block_run.launch(mpiexec, flag, 2, [exe, "--owner", owner, "--dump-pin"], two, "run")
        if rc2 != 0 or not block_run.witness(t2, 2):
            fails.append("P5: step-stage-gas map %s: exit %d, witness %s: %s" %
                         (owner, rc2, block_run.witness(t2, 2), t2.strip().split("\n")[-1][:200]))
            continue
        held, gl = {}, {}
        for r in (0, 1):
            for l in open(os.path.join(two, "OUTPUT", "pin-dump.rank%d.txt" % r)):
                l = l.rstrip("\n")
                if l.startswith("inflow"):
                    continue
                if l.startswith("group"):
                    gl.setdefault(r, []).append(l.split())
                else:
                    held.setdefault(ta_key(l), []).append(r)
        lost = [k for k in rp if k not in held]
        twice = [k for k, rs in held.items() if len(rs) > 1]
        extra = [k for k in held if k not in rp]
        wrong = [k for k in rp if k in held and held[k] != [own[int(k.split()[-1]) - 1]]]
        per = [sum(1 for rs in held.values() if rs == [r]) for r in (0, 1)]
        last = all([g[4] for g in gl.get(r, [])] == [x[4] for x in rl] for r in (0, 1))
        print("  P5 step-stage-gas map %s: %d parcels at 1 rank; at 2 ranks held %d and %d, lost %d, twice %d, not the "
              "1-rank line %d, on a rank that does not own the block %d; lastID equal %s" %
              (owner, len(rp), per[0], per[1], len(lost), len(twice), len(extra), len(wrong), last))
        if not rp or lost or twice or extra or wrong or not last:
            fails.append("P5: step-stage-gas map %s: %d parcels, lost %d, twice %d, other lines %d, wrong rank %d, "
                         "lastID equal %s" % (owner, len(rp), len(lost), len(twice), len(extra), len(wrong), last))


def main():
    mpiexec, flag, exe = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    fails = []
    for name, owner, make in decks(HERE):
        one, two = os.path.join(HERE, "OUTPUT", name, "n1"), os.path.join(HERE, "OUTPUT", name, "n2")
        make(one)
        make(two)
        rc1, t1 = block_run.launch(mpiexec, flag, 0, [exe, "--dump-pin"], one, "run")
        rc2, t2 = block_run.launch(mpiexec, flag, 2, [exe, "--owner", owner, "--dump-pin"], two, "run")
        if rc1 != 0 or rc2 != 0 or not block_run.witness(t2, 2):
            fails.append("P1: %s: exit %d (1 rank), %d (2 ranks), witness %s" % (name, rc1, rc2, block_run.witness(t2, 2)))
            continue
        ref = os.path.join(one, "OUTPUT", "pin-dump.rank0.txt")
        nlines = sum(1 for _ in open(ref))
        res = []
        for r in (0, 1):
            ok, at = block_run.same_file(ref, os.path.join(two, "OUTPUT", "pin-dump.rank%d.txt" % r))
            res.append("rank %d %s" % (r, "equal" if ok else "differs at line %s" % at))
            if not ok:
                fails.append("P2: %s: rank %d's dump differs from the 1-rank dump at line %s" % (name, r, at))
        g = groups(ref)
        print("  P %s, map %s: %d lines, groups %s; %s" % (name, owner, nlines,
                                                        ["nInjected %s lastID %s" % (x[3], x[4]) for x in g], "; ".join(res)))
        nin = sum(1 for l in open(ref) if l.startswith("inflow"))
        print("  P %s: %d inflow cells dumped (mdotGas and uGasFace)" % (name, nin))
        if nin == 0:
            fails.append("P2: %s: no inflow cell in the dump" % name)
        if name.startswith("pin-401-mdotmax"):
            cells = sum(1 for l in open(os.path.join(one, "INPUT", "bc.txt")) if re.match(r"\s+\d+(\s+\d+){4}\s+401$", l))
            per = {}
            for l in open(ref):
                if not l.startswith(("group", "inflow")):
                    c = tuple(l.split()[1:5])
                    per[c] = per.get(c, 0) + 1
            print("  P3 %s: %d parcels pinned in %d cells of %d inlet cells, %d to %d per cell" %
                  (name, sum(per.values()), len(per), cells, min(per.values() or [0]), max(per.values() or [0])))
            if len(per) != cells or min(per.values() or [0]) < 2:
                fails.append("P3: %s: %d of %d inlet cells pinned, the fewest parcels in one %d: the mdot-max branch "
                             "does not act in every inlet cell" % (name, len(per), cells, min(per.values() or [0])))
    ta_leg(mpiexec, flag, exe, fails)
    ini = open(DRAG).read()
    for tag, args in (("blocks3", ["--blocks", "3"]), ("blocks4", ["--blocks", "4"]),
                      ("periodic-x", ["--blocks", "2", "--no-inlet", "--periodic-x"]),
                      ("inlet403-4", ["--blocks", "4", "--inlet-code", "403"])):
        dd = os.path.join(HERE, "OUTPUT", "smoke-" + tag)
        block_run.box_deck(dd, args, ini)
        rc, text = block_run.launch(mpiexec, flag, 0, [exe, "--setup-only"], dd, "run")
        print("  P4 smoke %s: exit %d" % (tag, rc))
        if rc != 0:
            fails.append("P4: %s: set-up exit %d (%s)" % (tag, rc, text.strip().split("\n")[-1][:200]))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] mpi-block-pin: every rank pins every block as one rank does, from the inflow gas its owner "
          "broadcasts, on the three decks and both maps of the flow-limited one; the time-accurate deck's parcels are "
          "each held once, by their block's owner")


if __name__ == "__main__":
    main()

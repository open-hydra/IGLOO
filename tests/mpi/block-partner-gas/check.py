#!/usr/bin/env python3
"""mpi-partner-gas: at gas order 2 the ghost ring of every owned block is filled from the partner layers the parent
hands over, bit for bit the ring of the run on one rank.

    check.py <mpiexec> <numproc-flag> <blocksweep>

Three decks at gas order 2: infrastructure/two-fam-bc-2blk-ord2-dual's (two blocks of unequal cells joined by a 101
face), a 2-block box periodic in x (tools/make_box_case.py --blocks 2 --no-inlet --periodic-x --gradient 1000, a
101 face and a 201 pair between the blocks), and the same box with every x = const node plane curved
(--wave-x 0.3: x + 0.3 dx sin(0.6 j)). `blocksweep --gas INPUT/solfile.tec --partner-check` at 1 rank and, with
`--owner 0,1`, at 2 ranks x 1 thread. At 2
ranks the gas of the block a rank does not own is set to 1e30 (finite: 0*1e30 = 0 leaves no trace, a NaN would), the
partner layers of each rank face are handed through set_partner_face from the driver's copy of the gas file, then
the ghost gradients and the partners are filled; each rank writes its owned blocks' ring entries as hex words.
  G1  both runs exit 0; the 2-rank run reports its ranks
  G2  rank r's ring of its block equals the 1-rank ring of that block, entry by entry
  G3  the poison reaches no entry (no word of 1e29 or more in magnitude in either rank's ring)
  G4  layer 2 is read: the 2-rank run again with layer 2 handed as 1e30 (--poison-layer2); the ring entries that
      differ from G2's run are counted, printed on every deck and asserted above zero on the curved one (on the
      curved faces the edge and corner ghost nodes leave the layer-1 cell centres and read layer 2 with a small
      weight)
A layer never handed stops the run in checkPartnerSet (G1)."""
import os
import struct
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def poisoned(word):
    """The 64-bit hex word, as a double, is 1e29 or more in magnitude (the poison, or a weighted sum of it)."""
    x = struct.unpack("<d", int(word, 16).to_bytes(8, "little"))[0]
    return not abs(x) < 1e29


def rings(path):
    """{block: [line, ...]} of a ring file (its first column the block)."""
    out = {}
    for l in open(path):
        out.setdefault(int(l.split()[0]), []).append(l.rstrip("\n"))
    return out


def decks():
    yield "ord2-dual", lambda dd: block_run.case_deck(dd, os.path.join("infrastructure", "two-fam-bc-2blk-ord2-dual"))
    ini = open(os.path.join(block_run.TESTS, "standard", "drag-stokes", "input.ini")).read()
    assert ini.count("gas-order    = 1\n") == 1
    ini = ini.replace("gas-order    = 1\n", "gas-order    = 2\n")
    yield "periodic-x", lambda dd: block_run.box_deck(dd, ["--blocks", "2", "--no-inlet", "--periodic-x",
                                                            "--gradient", "1000"], ini)
    yield "wavy", lambda dd: block_run.box_deck(dd, ["--blocks", "2", "--no-inlet", "--periodic-x", "--gradient", "1000",
                                                      "--wave-x", "0.3"], ini)


def main():
    mpiexec, flag, exe = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    fails = []
    for name, make in decks():
        one, two = os.path.join(HERE, "OUTPUT", name, "n1"), os.path.join(HERE, "OUTPUT", name, "n2")
        make(one)
        make(two)
        gas = ["--gas", "INPUT/solfile.tec", "--partner-check"]
        rc1, t1 = block_run.launch(mpiexec, flag, 0, [exe] + gas, one, "run")
        rc2, t2 = block_run.launch(mpiexec, flag, 2, [exe, "--owner", "0,1"] + gas, two, "run")
        if rc1 != 0 or rc2 != 0 or not block_run.witness(t2, 2):
            fails.append("G1: %s: exit %d (1 rank), %d (2 ranks), witness %s; %s" %
                         (name, rc1, rc2, block_run.witness(t2, 2), (t1 + t2).strip().split("\n")[-1][:200]))
            continue
        ref = rings(os.path.join(one, "OUTPUT", "ring.rank0.txt"))
        for r, b in ((0, 1), (1, 2)):
            got = rings(os.path.join(two, "OUTPUT", "ring.rank%d.txt" % r))
            if sorted(got) != [b]:
                fails.append("G2: %s: rank %d's ring file holds blocks %r, expected [%d]" % (name, r, sorted(got), b))
                continue
            diff = [k for k, (x, y) in enumerate(zip(ref[b], got[b])) if x != y]
            npois = sum(1 for l in got[b] for w in l.split()[4:] if poisoned(w))
            print("  G %s: block %d on rank %d: %d ring entries, %d differ from the 1-rank ring, %d poisoned words" %
                  (name, b, r, len(got[b]), len(diff) + abs(len(ref[b]) - len(got[b])), npois))
            if diff or len(ref[b]) != len(got[b]):
                k = diff[0] if diff else min(len(ref[b]), len(got[b]))
                fails.append("G2: %s: block %d on rank %d: %d of %d entries differ, first %r against %r" %
                             (name, b, r, len(diff), len(ref[b]), (got[b] + [""])[k][:120], (ref[b] + [""])[k][:120]))
            if npois:
                fails.append("G3: %s: block %d on rank %d: %d ring words of 1e29 or more (the poison)" % (name, b, r, npois))
        p2 = os.path.join(HERE, "OUTPUT", name, "n2-poison2")
        make(p2)
        rc3, t3 = block_run.launch(mpiexec, flag, 2, [exe, "--owner", "0,1"] + gas + ["--poison-layer2"], p2, "run")
        if rc3 != 0:
            fails.append("G4: %s: the run with layer 2 poisoned exits %d" % (name, rc3))
            continue
        nread = 0
        for r in (0, 1):
            a = open(os.path.join(two, "OUTPUT", "ring.rank%d.txt" % r)).read().splitlines()
            c = open(os.path.join(p2, "OUTPUT", "ring.rank%d.txt" % r)).read().splitlines()
            nread += sum(1 for x, y in zip(a, c) if x != y) + abs(len(a) - len(c))
        print("  G4 %s: %d ring entries read layer 2 (they change when it is handed as 1e30)" % (name, nread))
        if name == "wavy" and nread == 0:
            fails.append("G4: wavy: no ring entry reads layer 2: the deck cannot see a wrong layer 2")
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] mpi-partner-gas: each owned block's ghost ring at 2 ranks is the 1-rank ring, bit for bit, "
          "on the three decks; the curved one reads layer 2")


if __name__ == "__main__":
    main()

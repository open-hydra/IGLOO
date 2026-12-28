#!/usr/bin/env python3
"""mpi-ghost-junction: at gas order 2 in block mode the ghost ring of every block a rank owns is the 1-rank ring, word
for word, on decks where one face meets the blocks of several ranks and where three or four blocks meet.

    check.py <mpiexec> <numproc-flag> <blocksweep>

Decks (tools/block_run.lattice_deck: blocks on one lattice of 0.01 m cells, a gas that differs in every cell;
standard/drag-stokes's input.ini with gas-order = 2):
  tee         block 1 (4 x 8 x 4 cells) has blocks 2 (rows 1-3) and 3 (rows 4-8) behind its face 2; 2 and 3 meet at
              y = 0.03 m
  tee-curved  the same with the planes x = const and y = const curved (wave 0.3)
  corner      four blocks of 4 x 4 x 3 cells around one edge along z, curved likewise
  layer       the tee one cell thick (planar), a wall (301) on y = 0 and a symmetry plane (300) on y = 0.08 m, the
              two faces beside the junction
  layer-curved  the same curved (x and y as tee-curved, independent of z)
`blocksweep --gas INPUT/solfile.tec --ring-check` at 1 rank and under each map of LEGS, 1 thread, each map plain and
with --poison (the gas of every block another rank owns set to 1e30 before the fill):
  R1  every run exits 0 within 120 s; a multi-rank run reports its ranks
  R2  each rank's ring file holds the blocks it owns, each ring entry the 1-rank entry, word for word
  R3  no ring word is 1e29 or more in magnitude
  R4  the ghost links that read another rank's block, per rank (n l2 rg): n > 0 summed over the ranks of every
      multi-rank leg; on each curved deck's one-block-per-rank leg some of them read the source block's second layer
      (l2 > 0: a node at depth 2 or more, or a ring node beyond the shared face, which the linear fill takes from
      layers 1 and 2) and some a node of the source block's ring (rg > 0); on the one-layer decks, where no link
      reaches the second layer (measured), rg > 0 alone: 4 ring reads at 3 ranks, at the wall and beyond the open
      faces, none at the symmetry side (a ghost node on a 300 plane mirrors its own block: no link); the symmetry
      side enters R2 through the corner node mirrored from a face ghost another rank sent
A leg with one rank more than blocks has a rank that owns none (it fills no ring, sends and receives nothing) and must
end like the others (R1)."""
import os
import re
import struct
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TIMEOUT = 120
READS = re.compile(r"\[blocksweep\] rank (\d+): links read another rank \(n l2 rg\)\s+(\d+)\s+(\d+)\s+(\d+)")
SIDES = {(1, 3): 301, (2, 3): 301, (1, 4): 300, (3, 4): 300}
DECKS = (("tee", block_run.TEE, 0.0, None), ("tee-curved", block_run.TEE, 0.3, None),
         ("corner", block_run.CORNER, 0.3, None), ("layer", block_run.TEE1, 0.0, SIDES),
         ("layer-curved", block_run.TEE1, 0.3, SIDES))
# (ranks, map) per deck: one block per rank first
LEGS = {"tee": ((3, "0,1,2"), (2, "0,1,1"), (2, "0,0,1"), (4, "0,1,2")),
        "tee-curved": ((3, "0,1,2"), (2, "0,1,1")),
        "corner": ((4, "0,1,2,3"), (2, "0,1,1,0"), (5, "0,1,2,3")),
        "layer": ((3, "0,1,2"), (2, "0,1,1"), (4, "0,1,2")),
        "layer-curved": ((3, "0,1,2"), (2, "0,0,1"))}


def poisoned(word):
    """The 64-bit hex word, as a double, is 1e29 or more in magnitude (the poison, or a weighted sum of it)."""
    x = struct.unpack("<d", int(word, 16).to_bytes(8, "little"))[0]
    return not abs(x) < 1e29


def rings(path):
    """{block: [line, ...]} of a ring file (its first column the block)."""
    out = {}
    for line in open(path):
        out.setdefault(int(line.split()[0]), []).append(line.rstrip("\n"))
    return out


def main():
    mpiexec, flag, exe = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    ini = open(os.path.join(block_run.TESTS, "standard", "drag-stokes", "input.ini")).read()
    assert ini.count("gas-order    = 1\n") == 1
    ini = ini.replace("gas-order    = 1\n", "gas-order    = 2\n")
    cmd = [exe, "--gas", "INPUT/solfile.tec", "--ring-check"]
    fails = []
    for name, boxes, wave, codes in DECKS:
        one = os.path.join(HERE, "OUTPUT", name, "n1")
        block_run.lattice_deck(one, ini, boxes, wave, codes=codes)
        rc, text = block_run.launch(mpiexec, flag, 0, cmd, one, "run", timeout=TIMEOUT)
        if rc != 0:
            fails.append("R1: %s at 1 rank: exit %s: %s" % (name, rc, block_run.stop_line(text)))
            continue
        ref = rings(os.path.join(one, "OUTPUT", "ring.rank0.txt"))
        print("  %s: 1 rank, %s ring entries per block" % (name, [len(ref[b]) for b in sorted(ref)]))
        for n, owner in LEGS[name]:
            own = [int(x) for x in owner.split(",")]
            for poison in (False, True):
                tag = "%s map %s at %d ranks%s" % (name, owner, n, " poisoned" if poison else "")
                dd = os.path.join(HERE, "OUTPUT", name, "n%d-%s%s" % (n, owner.replace(",", ""), "-p" if poison else ""))
                block_run.lattice_deck(dd, ini, boxes, wave, codes=codes)
                rc, text = block_run.launch(mpiexec, flag, n, cmd[:1] + ["--owner", owner] + cmd[1:] +
                                            (["--poison"] if poison else []), dd, "run", timeout=TIMEOUT)
                if rc != 0 or not block_run.witness(text, n):
                    fails.append("R1: %s: exit %s, witness %s: %s" % (tag, "none (not ended within %d s)" % TIMEOUT
                                                                      if rc is None else rc,
                                                                      block_run.witness(text, n),
                                                                      block_run.stop_line(text)))
                    continue
                ndiff, npois, nent = 0, 0, 0
                for r in range(n):
                    got = rings(os.path.join(dd, "OUTPUT", "ring.rank%d.txt" % r))
                    want = [b for b in sorted(ref) if own[b - 1] == r]
                    if sorted(got) != want:
                        fails.append("R2: %s: rank %d's ring file holds blocks %r, expected %r" % (tag, r, sorted(got),
                                                                                                  want))
                        continue
                    for b in want:
                        diff = [k for k, (x, y) in enumerate(zip(ref[b], got[b])) if x != y]
                        nd = len(diff) + abs(len(ref[b]) - len(got[b]))
                        ndiff += nd
                        nent += len(got[b])
                        npb = sum(1 for ln in got[b] for w in ln.split()[4:] if poisoned(w))
                        npois += npb
                        if nd:
                            k = diff[0] if diff else min(len(ref[b]), len(got[b]))
                            fails.append("R2: %s: block %d on rank %d: %d of %d entries differ, first %r against %r" %
                                         (tag, b, r, nd, len(ref[b]), (got[b] + [""])[k][:100],
                                          (ref[b] + [""])[k][:100]))
                        if npb:
                            fails.append("R3: %s: block %d on rank %d: %d ring words of 1e29 or more" % (tag, b, r,
                                                                                                       npb))
                reads = [tuple(int(x) for x in m[1:]) for m in READS.findall(text)]
                tot = [sum(v[i] for v in reads) for i in range(3)]
                print("  %s: %d ring entries, %d differ from the 1-rank ring, %d poisoned words; links reading "
                      "another rank n %d, its layer 2 %d, its ring %d (%d rank lines)" %
                      (tag, nent, ndiff, npois, tot[0], tot[1], tot[2], len(reads)))
                if len(reads) != n or tot[0] == 0:
                    fails.append("R4: %s: %d rank lines, n = %d" % (tag, len(reads), tot[0]))
                if wave and n == len(boxes) and ((tot[1] == 0 and codes is None) or tot[2] == 0):
                    fails.append("R4: %s: no link reads the source's layer 2 (%d) or its ring (%d)" % (tag, tot[1],
                                                                                                      tot[2]))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] mpi-ghost-junction: every owned block's ghost ring is the 1-rank ring, word for word, on the tee, "
          "the curved tee, the corner and the one-layer tees, under every map, the other ranks' gas poisoned or not")


if __name__ == "__main__":
    main()

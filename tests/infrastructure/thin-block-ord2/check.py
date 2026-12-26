#!/usr/bin/env python3
"""thin-block-ord2: at gas order 2 a block one cell thick fills its ghost ring from its own cells, faces, edges and
corners, in the gas and in the ghost node positions.

    check.py <IGLOO> <blocksweep>

Decks (tools/make_box_case.py, standard/drag-stokes's input.ini with gas-order = 2), each block one cell thick along
one direction:
  x3  --nx 2 --blocks 2          two blocks one cell thick along x, joined by a 101 face (3D, 5 x 5 cells across)
  y3  --ny 1                     one block one cell thick along y (3D)
  x2  --nx 2 --blocks 2 --nz 1   as x3, planar 2D
  y2  --ny 1 --nz 1              as y3, planar 2D
A block one cell thick along z is planar: any block with one cell along k makes the mesh 2D (mesh2D, allocate_blocks).
The side faces are 400 (linear fill, no mirror). Each deck with a uniform gas and with T linear in x (--gradient
1000): the gas is a function of x alone.

R  `blocksweep --gas INPUT/solfile.tec --partner-check --ring-all` at 1 rank: every ring entry and its node against
   the known value (2D: the entries at k = 1, the only layer a planar block has and reads):
   - gas, every field, bit for bit: the value g(i) of its column; for a column outside the block, i = 0 or N + 1,
     the partner's adjacent cell through a 101 face, else 2 g(1) - g(2) (N >= 2) or g(1) (N = 1, the zero gradient:
     2 c - c = c exactly), from the face on; so with the uniform gas every entry is the cell's value;
   - node positions: the lattice of the cell centres continued, ((I - 1/2) dx, (j - 1/2) dy, (k - 1/2) dz), I the
     global column, within 2e-15 m (the node coordinates are printed with 16 digits, 7.5e-17 m at 0.15 m; a centre,
     a face centre and the reflection 2 f - c, then the corner's a + b - c, add at most 1.3e-15 m);
   - the interior uniform along y and z (the deck itself).
T1 `IGLOO` on x3 twice at 1 thread, the heap filled with 165 and with 85 at each allocation (MALLOC_PERTURB_): both
   exit 0 and write the source field and an exit record with rows;
T2 every file of their OUTPUT/ byte for byte equal (a read of memory the solver never wrote moves with the fill)."""
import glob
import os
import shutil
import struct
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TESTS = os.path.join(HERE, "..", "..")
LX, LY, LZ, NY, NZ = 0.15, 0.05, 0.05, 5, 5
DECKS = (("x3", ["--nx", "2", "--blocks", "2"], 2, NY, NZ),
         ("y3", ["--ny", "1"], 60, 1, NZ),
         ("x2", ["--nx", "2", "--blocks", "2", "--nz", "1"], 2, NY, 1),
         ("y2", ["--ny", "1", "--nz", "1"], 60, 1, 1))
GASES = (("uniform", []), ("linear", ["--gradient", "1000"]))
TOL_NODE = 2e-15


def deck(dd, args):
    shutil.rmtree(dd, ignore_errors=True)
    os.makedirs(os.path.join(dd, "OUTPUT"))
    subprocess.check_call([sys.executable, "-B", os.path.join(TESTS, "tools", "make_box_case.py"),
                           os.path.join(dd, "INPUT")] + args, stdout=subprocess.DEVNULL)
    for f in ("phase.txt", "properties.dat"):
        shutil.copy(os.path.join(TESTS, "standard", "drag-stokes", "INPUT", f), os.path.join(dd, "INPUT"))
    ini = open(os.path.join(TESTS, "standard", "drag-stokes", "input.ini")).read()
    assert ini.count("gas-order    = 1\n") == 1
    open(os.path.join(dd, "input.ini"), "w").write(ini.replace("gas-order    = 1\n", "gas-order    = 2\n"))


def word(h):
    return struct.unpack(">d", bytes.fromhex(h))[0]


def ring(path):
    """{block: {(i, j, k): (gas words, node or None)}}"""
    out = {}
    for line in open(path):
        t = line.split()
        b, i, j, k = (int(x) for x in t[:4])
        if "node" in t:
            p = t.index("node")
            gas, node = t[4:p], tuple(word(x) for x in t[p + 1:p + 4])
        else:
            gas, node = t[4:], None
        out.setdefault(b, {})[(i, j, k)] = (gas, node)
    return out


def check_ring(name, rg, nxb, ny, nz, fails):
    nb = len(rg)
    planar = nz == 1
    n_gas = n_node = 0
    worst = 0.0
    for b in sorted(rg):
        ent = rg[b]
        g = {}
        for (i, j, k), (gas, _) in ent.items():
            if 1 <= i <= nxb and 1 <= j <= ny and 1 <= k <= nz:
                if i not in g:
                    g[i] = gas
                elif gas != g[i]:
                    fails.append("R %s: block %d cell (%d, %d, %d): the deck's gas is not uniform along y, z" %
                                 (name, b, i, j, k))
                    return
        def col(i):
            if 1 <= i <= nxb:
                return g[i]
            left = i < 1
            partner = b - 1 if left else b + 1
            if 1 <= partner <= nb:
                return ring_col(rg, partner, nxb if left else 1, ny, nz)
            a, c = (g[1], g[min(2, nxb)]) if left else (g[nxb], g[max(nxb - 1, 1)])
            return ["%016X" % struct.unpack(">Q", struct.pack(">d", 2.0 * word(x) - word(y)))[0] for x, y in zip(a, c)]
        for (i, j, k), (gas, node) in sorted(ent.items()):
            if planar and k != 1:
                continue
            want = col(i)
            n_gas += 1
            if gas != want:
                fails.append("R %s: block %d entry (%d, %d, %d): gas %s, known %s" % (name, b, i, j, k,
                                                                                     " ".join(gas[:6]),
                                                                                     " ".join(want[:6])))
                if len(fails) > 12:
                    return
            if node is None:
                fails.append("R %s: block %d entry (%d, %d, %d): no node position dumped" % (name, b, i, j, k))
                return
            I = (b - 1) * nxb + i
            lat = ((I - 0.5) * LX / (nb * nxb), (j - 0.5) * LY / ny, (k - 0.5) * LZ / nz)
            d = max(abs(a - c) for a, c in zip(node, lat))
            worst = max(worst, d)
            n_node += 1
            if not d <= TOL_NODE:
                fails.append("R %s: block %d entry (%d, %d, %d): node %r, lattice %r (%.3e m)" % (name, b, i, j, k,
                                                                                             node, lat, d))
                if len(fails) > 12:
                    return
    print("  R %s: %d blocks, %d entries' gas against the known value, %d nodes against the lattice (worst %.3e m)" %
          (name, nb, n_gas, n_node, worst))
    if n_gas == 0:
        fails.append("R %s: no ring entry checked" % name)


def ring_col(rg, b, i, ny, nz):
    for (ii, j, k), (gas, _) in rg[b].items():
        if ii == i and 1 <= j <= ny and 1 <= k <= nz:
            return gas
    raise KeyError((b, i))


def main():
    exe, bsw = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    fails = []
    env1 = dict(os.environ, OMP_NUM_THREADS="1")
    for dname, dargs, ncx, ny, nz in DECKS:
        for gname, gargs in GASES:
            name = "%s-%s" % (dname, gname)
            dd = os.path.join(HERE, "OUTPUT", name)
            deck(dd, dargs + gargs)
            with open(os.path.join(dd, "run.out"), "w") as o:
                rc = subprocess.call([bsw, "--gas", "INPUT/solfile.tec", "--partner-check", "--ring-all"], cwd=dd,
                                     stdout=o, stderr=subprocess.STDOUT, env=env1)
            path = os.path.join(dd, "OUTPUT", "ring.rank0.txt")
            if rc != 0 or not os.path.isfile(path):
                fails.append("R %s: blocksweep exit %d, ring dump %s" % (name, rc, os.path.isfile(path)))
                continue
            nblocks = 2 if "--blocks" in dargs else 1
            check_ring(name, ring(path), ncx // nblocks, ny, nz, fails)
    outs = {}
    for fill in ("165", "85"):
        dd = os.path.join(HERE, "OUTPUT", "fill" + fill)
        deck(dd, ["--nx", "2", "--blocks", "2"])
        env = dict(env1, MALLOC_PERTURB_=fill)
        with open(os.path.join(dd, "run.out"), "w") as o:
            rc = subprocess.call([exe], cwd=dd, stdout=o, stderr=subprocess.STDOUT, env=env)
        files = sorted(os.path.basename(f) for f in glob.glob(os.path.join(dd, "OUTPUT", "*")))
        rows = [l for l in open(os.path.join(dd, "OUTPUT", "outloc-A.dat")).read().splitlines()[2:] if l.strip()] \
            if "outloc-A.dat" in files else []
        print("  T1 fill %s: exit %d, %d files, %d exit rows" % (fill, rc, len(files), len(rows)))
        if rc != 0 or not rows or "source.tec" not in files:
            fails.append("T1 fill %s: exit %d, files %s, %d exit rows" % (fill, rc, files, len(rows)))
        outs[fill] = (dd, files)
    if not any(f.startswith("T1") for f in fails):
        (da, fa), (db, fb) = outs["165"], outs["85"]
        differ = [f for f in fa if f not in fb or open(os.path.join(da, "OUTPUT", f), "rb").read() !=
                  open(os.path.join(db, "OUTPUT", f), "rb").read()]
        print("  T2: %d files, %d differ between the two fills %s" % (len(fa), len(differ), differ))
        if differ or fa != fb:
            fails.append("T2: %s differ between the heap fills 165 and 85" % (differ or "the file lists"))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] thin-block-ord2: blocks one cell thick along x and y, 3D and 2D: every ring entry the known value, "
          "every node on the lattice; the solve independent of the heap's fill")


if __name__ == "__main__":
    main()

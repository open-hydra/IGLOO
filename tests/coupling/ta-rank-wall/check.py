#!/usr/bin/env python3
"""ta-rank-wall: the wall file and the population file's wall window of a time-accurate run in block mode, against
the one-rank run of the same mesh.

Deck: tools/make_box_case.py --blocks 2 --no-inlet --outlet-code 301 --gradient 1000 (the wall x = Lx on block 2;
the 4-block twin --blocks 4, the wall on block 4), coupling/step-wall's input.ini with Stokes drag and Stokes heat,
erosion/wall-flux's phase.txt (A 2 groups, B 1) and properties.dat; POP below: parcels in every block aimed at the
wall. Legs: 2 blocks at 1 rank and at 2 (map 0,1), 4 blocks at 1 rank and at 4 (map 0,1,2,3), each 1 thread:
  a  `stepdrive out 1 1e-5 75 50 number 0 0 0 OUTPUT/popout-half.bin`: an output after step 50 (wall-1,
     popout-1.bin), the population file after step 75, inside the second window; 1e-5 s is below every offer of
     these parcels (the first: 1.9e-5 s)
  b  continued from a's popout-half.bin of the same rank count, `out 1 1e-5 125 50 number 0 75 1
     OUTPUT/popout-end.bin popout-half.bin`: outputs after global steps 100, 150 and 200 (wall-2 to wall-4); the
     second window holds steps 51-75 of leg a, read back from the file, and 76-100 of leg b
Comparisons, each n-rank leg against the 1-rank leg:
  W1  every cell-centred value of the wall zone (B2F2; B4F2 on the twin) of wall-1..4.tec: the printed tokens equal,
      or |a - b| <= 2 g(n_c - 1) / (1 - g(n_c - 1)) max|a, b| + half a unit of the larger value's last printed digit
      + 2 u max|a, b| (the read-back and the one operation after the sum, rdot); n_c the impacts in that cell in that
      window (the 1-rank exit records with bc 301 and a time in the window), g(k) = k u / (1 - k u), u = 2^-53 (the
      deposits are >= 0: the bound of a sum of n_c terms in another order); exactly 0 where the 1-rank value is 0
  W2  the closed window of popout-1..4.bin (its raw sums): span and last span bit for bit, each sum within the same
      bound relative (no print rule), exactly 0 where the 1-rank sum is 0
  W3  tools/rank_compare.py --pop on each leg's OUTPUT (popout files' live slots, exit records): exact
  O   each snapshot and exit file of both legs byte for byte the 1-rank file (the merge's (group, ID) order; one
      rank writes slot order, ID order here); non-vacuity, asserted: a pair of parcels of one group in a snapshot
      whose lower ID lies in a block of a higher rank (a merge that kept the shards' order would invert it)
  W4  the rank witness of each n-rank run; non-vacuity, asserted on each 1-rank run: a nonzero wall value in at least
      two windows, an impact of a parcel that started in a block of another owner than the wall's block, and an
      impact in the second window before the restart (the window the file carries, which every rank reads)
Empty shards, the 2-block deck at 1 rank and at 2 (map 0,1), one step and one output, binary and text particle files:
  E1  POP_E1, every parcel in block 1, one step of 1e-5 s: rank 1's snapshot shard holds no row
  E2  POP_E2, every parcel 0.5 mm from the wall at 100 m/s, one step of 1e-5 s (the gap takes 5e-6 s): every parcel
      impacts, the snapshot holds no parcel
  E3  POP_E3, a parcel of each material 0.5 and 0.2 mm before the rank face at 100 m/s, one step of 1e-5 s: both
      cross it in the step before the output, the 2-rank run hands both over at the step's end (events >= 2, its
      hand-over line), and the snapshot holds each once
  each: snapshot-A-1 and snapshot-B-1 byte for byte the 1-rank files (the slots are in ID order there, so slot order
  and the merge's (group, ID) order agree), rank_compare.py on the two OUTPUT directories (no rank's shard left; a
  parcel held twice or lost each on its line), and the row count the case wants (E1, E3: every parcel of the
  material; E2: none)
A lost parcel in a reused slot, the 2-block deck with symmetry planes at y = 0 and y = Ly, at 1 rank and at 2 (map
0,1), two steps of 1e-5 s, one output, text files:
  L   POP_L: parcel 1 0.5 mm from the wall at 100 m/s (it leaves through the wall in step 1 and frees its slot on
      rank 1); parcel 2 0.5 mm before the rank face at 100 m/s along x and 19000 m/s along y from y = 1 mm (3 mirrors
      in step 1, the rank face crossed: handed into the freed slot at the step's end; 4 mirrors in step 2: lost, bc 0):
      the exit file byte for byte the 1-rank file (parcel 2's exit angle and face area 0, not parcel 1's);
      non-vacuity: parcel 1's record bc 301, parcel 2's bc 0, a hand-over at the end of a step. The rows are read by
      the layout's widths (6F12.6, 2E13.6, I(w), ES16.8, I5, E13.6; w 20, or 8 in a file begun by IGLOO 2.3, from the
      row's length): parcel 2's speed fills its column
  R   a parcel read into a used slot: `run 1 1e-5 1` of parcel 2 alone at 1 rank writes p2.bin at 1e-5 s; the oracle
      continues it alone (`run 1 1e-5 1 ... p2.bin`: one record, bc 0); `run 1 1e-5 2 ... --reread 1 p2.bin` of
      parcel 1 alone, at 1 rank and at 2: parcel 1 leaves through the wall in step 1, p2.bin is read into its slot
      after it, parcel 2 is lost in step 2: its record the oracle's row byte for byte (angle and face area 0);
      non-vacuity: the first record bc 301 with a face area above 0, the second bc 0
Usage: check.py <mpiexec> <numproc-flag> <stepdrive>"""
import decimal
import os
from struct import error as struct_error
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "..", "tools")
sys.path.insert(0, TOOLS)
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import block_run  # noqa: E402
import igloo_particles as ipf  # noqa: E402
import step_tools as st  # noqa: E402
import walltec  # noqa: E402

TESTS = os.path.join(HERE, "..", "..")
U = 2.0 ** -53
LX, H, NY, NZ = 0.15, 0.01, 5, 5
MATS = ["A", "B"]
TAGS = ["-1", "-2", "-3", "-4"]
POP = [("A", 1, 0.1407, 0.013, 0.024, 100.0, 0.0, 0.0, 600.0, 3e-5, 1e5),
       ("A", 2, 0.1203, 0.027, 0.035, 80.0, 20.0, 0.0, 600.0, 4e-5, 2e4),
       ("B", 1, 0.1009, 0.043, 0.016, 90.0, 0.0, 15.0, 600.0, 3e-5, 5e4),
       ("A", 1, 0.0604, 0.032, 0.007, 100.0, 0.0, 0.0, 600.0, 5e-5, 1e4),
       ("A", 1, 0.0406, 0.018, 0.042, 100.0, 0.0, 0.0, 600.0, 5e-5, 1e4),
       ("B", 1, 0.0203, 0.006, 0.028, 100.0, 0.0, 0.0, 600.0, 4e-5, 3e4),
       ("A", 2, 0.0107, 0.047, 0.047, 100.0, 0.0, 0.0, 600.0, 5e-5, 1e4),
       ("A", 1, 0.0712, 0.022, 0.022, 30.0, 0.0, 0.0, 600.0, 2e-5, 1e5),
       ("B", 1, 0.1306, 0.035, 0.045, -20.0, 0.0, 0.0, 600.0, 2e-5, 1e5)]

POP_E1 = [("A", 1, 0.0104, 0.013, 0.024, 10.0, 0.0, 0.0, 600.0, 3e-5, 1e5),
          ("A", 2, 0.0302, 0.027, 0.035, 10.0, 2.0, 0.0, 600.0, 4e-5, 2e4),
          ("A", 1, 0.0505, 0.032, 0.007, 10.0, 0.0, 0.0, 600.0, 5e-5, 1e4),
          ("B", 1, 0.0207, 0.043, 0.016, 10.0, 0.0, 1.5, 600.0, 3e-5, 5e4),
          ("B", 1, 0.0603, 0.006, 0.028, 10.0, 0.0, 0.0, 600.0, 4e-5, 3e4)]
POP_E2 = [(m, gr, LX - 5e-4, y, z, 100.0, 0.0, 0.0, T, d, N) for (m, gr, _, y, z, _, _, _, T, d, N) in POP_E1]
POP_L = [("A", 1, LX - 5e-4, 0.025, 0.024, 100.0, 0.0, 0.0, 600.0, 3e-5, 1e5),
         ("A", 1, 0.5 * LX - 5e-4, 0.001, 0.024, 100.0, 19000.0, 0.0, 600.0, 3e-5, 1e5)]
EXIT_W = [12] * 6 + [13, 13, None, 16, 5, 13]  # the time-accurate exit row: 6F12.6, 2E13.6E2, J(w), ES16.8E2, I5, E13.6E2
ID_W = (8, 20)                                  # the ID column's widths IGLOO writes (8: a file begun by IGLOO 2.3)


def exit_widths(body):
    """The columns' widths of an exit row, the ID column's from the row's length; None for any other length."""
    w = len(body) - sum(x for x in EXIT_W if x)
    return [x or w for x in EXIT_W] if w in ID_W else None
POP_E3 = [("A", 1, 0.5 * LX - 5e-4, 0.013, 0.024, 100.0, 0.0, 0.0, 600.0, 3e-5, 1e5),
          ("B", 1, 0.5 * LX - 2e-4, 0.043, 0.016, 100.0, 0.0, 0.0, 600.0, 3e-5, 5e4)]


def g(k):
    return k * U / (1.0 - k * U) if k > 0 else 0.0


def make(dd, blocks, pop=POP, binary=True, sym=False):
    ini = open(os.path.join(TESTS, "coupling", "step-wall", "input.ini")).read()
    if not binary:
        if ini.count("particle-format = binary\n") != 1:
            raise SystemExit("[FAIL] step-wall's input.ini lacks 'particle-format = binary'")
        ini = ini.replace("particle-format = binary\n", "")
    for a, b in (("drag          = NoDrag\n", "drag          = Stokes\n"),
                 ("heat-transfer = NoHeat\n", "heat-transfer = Stokes\n")):
        if ini.count(a) != 1:
            raise SystemExit("[FAIL] step-wall's input.ini lacks %r" % a)
        ini = ini.replace(a, b)
    block_run.box_deck(dd, ["--blocks", str(blocks), "--no-inlet", "--outlet-code", "301", "--gradient", "1000"] +
                       (["--sym-face", "3"] if sym else []), ini)
    if sym:
        # face 4 a symmetry plane too: its 400 header records (b face m n 1 code) written 300
        bc = os.path.join(dd, "INPUT", "bc.txt")
        out, n = [], 0
        for line in open(bc):
            w = line.split()
            if len(w) == 6 and w[1] == "4" and w[5] == "400":
                line = line[:line.rstrip().rfind("400")] + "300\n"
                n += 1
            out.append(line)
        if not n:
            raise SystemExit("[FAIL] make: no face-4 record of code 400 in bc.txt")
        open(bc, "w").write("".join(out))
    for f in ("phase.txt", "properties.dat"):
        shutil.copy(os.path.join(TESTS, "erosion", "wall-flux", "INPUT", f), os.path.join(dd, "INPUT", f))
    with open(os.path.join(dd, "pop.txt"), "w") as f:
        f.write("material group x y z u v w T d N\n")
        for r in pop:
            f.write("%s %d " % r[:2] + " ".join(repr(v) for v in r[2:]) + "\n")


def leg(mpiexec, flag, drv, root, tag, blocks, n, fails):
    owner = ",".join(str(r) for r in range(blocks)) if n > 1 else None
    pre = [drv] + (["--owner", owner] if owner else [])
    da, db = os.path.join(root, tag + "-a"), os.path.join(root, tag + "-b")
    make(da, blocks)
    make(db, blocks)
    rca, ta = block_run.launch(mpiexec, flag, n if owner else 0, pre + ["out", "1", "1e-5", "75", "50", "number",
                                                                       "0", "0", "0", "OUTPUT/popout-half.bin"], da,
                               "run")
    if rca == 0:
        shutil.copy(os.path.join(da, "OUTPUT", "popout-half.bin"), os.path.join(db, "popout-half.bin"))
    rcb, tb = block_run.launch(mpiexec, flag, n if owner else 0, pre + ["out", "1", "1e-5", "125", "50", "number",
                                                                       "0", "75", "1", "OUTPUT/popout-end.bin",
                                                                       "popout-half.bin"], db, "run")
    for rc, t, x in ((rca, ta, "a"), (rcb, tb, "b")):
        if rc != 0:
            fails.append("%s leg %s: exit %d: %s" % (tag, x, rc, block_run.stop_line(t)))
        if owner and not block_run.witness(t, n):
            fails.append("%s leg %s: no rank witness 'MPI ranks = %d'" % (tag, x, n))
    return dict(a=da, b=db, ok=rca == 0 and rcb == 0, blocks=blocks, n=n)


def raw_zone(path, title):
    """{name: [token, ...]} of the cell-centred values of zone title, as printed."""
    names, out, zone, vals = [], None, None, []

    def close():
        nonlocal out
        if zone is None or zone[0] != title:
            return
        ti, I, J, K, cen = zone
        nn, nc = I * J * K, max(I - 1, 1) * max(J - 1, 1) * max(K - 1, 1)
        pos, out = 0, {}
        for i, nm in enumerate(names):
            sz = nc if i + 1 in cen else nn
            if i + 1 in cen:
                out[nm] = vals[pos:pos + sz]
            pos += sz
    for line in open(path):
        s = line.strip()
        if not s:
            continue
        up = s.upper()
        if up.startswith("VARIABLES"):
            names = walltec._names(s)
        elif up.startswith("ZONE"):
            close()
            ti = walltec.re.search(r'\bT\s*=\s*"?([^",]+?)"?\s*,', s).group(1).strip()
            dims = [int(walltec.re.search(r'\b%s\s*=\s*(\d+)' % d, s).group(1)) for d in ("I", "J", "K")]
            zone, vals = (ti, dims[0], dims[1], dims[2], walltec._centred(s, len(names))), []
        elif zone is not None:
            vals.append(s)
    close()
    return out


def unit(tok):
    return float(decimal.Decimal(1).scaleb(decimal.Decimal(tok).as_tuple().exponent))


def window_ends(d):
    return [float(w[2]) for w in (ln.split() for ln in open(os.path.join(d, "OUTPUT", "step-log.txt")))
            if w and w[0] == "OUT"]


def impacts(leg_):
    """{window: {(j, k): count}} and the impacting (material, group, ID) per window, from the exit records with bc 301
    of legs a and b (a population parcel's ID: its row's rank within its material and group in POP)."""
    ends = window_ends(leg_["a"]) + window_ends(leg_["b"])
    tk = [0.0] + ends
    out, ids = {t: {} for t in TAGS}, {t: [] for t in TAGS}
    for d in (leg_["a"], leg_["b"]):
        for m in MATS:
            p = os.path.join(d, "OUTPUT", "outloc-%s.bin" % m)
            for r in (ipf.read(p)[1] if os.path.isfile(p) else []):
                if int(r["bc"]) != 301:
                    continue
                for w, t in enumerate(TAGS):
                    if tk[w] < r["time"] <= tk[w + 1]:
                        c = (int(r["Y"] // H) + 1, int(r["Z"] // H) + 1)
                        out[t][c] = out[t].get(c, 0) + 1
                        ids[t].append((m, int(r["group"]), int(r["ID"])))
    return out, ids, ends


def compare(one, many, fails):
    lab = "%d ranks (%d blocks)" % (many["n"], many["blocks"])
    nc, ids, ends = impacts(one)
    if len(ends) != 4:
        fails.append("%s: the 1-rank step logs hold %d outputs, expected 4" % (lab, len(ends)))
        return
    zt = "B%dF2" % one["blocks"]
    worst, nz_w = 0.0, 0
    for w, t in enumerate(TAGS):
        d1, dn = (one["a"], many["a"]) if w < 1 else (one["b"], many["b"])
        za = raw_zone(os.path.join(d1, "OUTPUT", "wall%s.tec" % t), zt)
        zb = raw_zone(os.path.join(dn, "OUTPUT", "wall%s.tec" % t), zt)
        if not za or not zb or sorted(za) != sorted(zb):
            fails.append("%s W1 wall%s.tec: zone %s %s / %s" % (lab, t, zt, sorted(za or {}), sorted(zb or {})))
            continue
        nonzero = 0
        for name in za:
            for idx, (ta_, tb_) in enumerate(zip(za[name], zb[name])):
                a, b = float(ta_), float(tb_)
                nonzero += a != 0.0
                if ta_ == tb_:
                    continue
                c = (idx % NY + 1, idx // NY + 1)
                k = nc[t].get(c, 0)
                big = max(abs(a), abs(b))
                bound = 2 * g(k - 1) / (1 - g(k - 1)) * big + 0.5 * unit(ta_ if abs(a) >= abs(b) else tb_) + 2 * U * big
                if a == 0.0 or abs(a - b) > bound:
                    fails.append("%s W1 wall%s.tec %s cell %r: %s against %s (bound %.3e, %d impacts)" %
                                 (lab, t, name, c, tb_, ta_, bound, k))
                elif bound > 0:
                    worst = max(worst, abs(a - b) / bound)
        nz_w += nonzero > 0
        pa = st.decode_window(os.path.join(d1, "OUTPUT", "popout%s.bin" % t))
        pb = st.decode_window(os.path.join(dn, "OUTPUT", "popout%s.bin" % t))
        if pa is None or pb is None or (pa["span"], pa["last_span"]) != (pb["span"], pb["last_span"]) or \
                len(pa["faces"]) != len(pb["faces"]):
            fails.append("%s W2 popout%s.bin: windows %r / %r" % (lab, t, pa and pa["last_span"],
                                                                    pb and pb["last_span"]))
            continue
        for fa, fb in zip(pa["faces"], pb["faces"]):
            s = fa["shape"]
            for idx, (a, b) in enumerate(zip(fa["last"], fb["last"])):
                j = (idx // (s[0] * s[1])) % s[2] + 1
                kk = idx // (s[0] * s[1] * s[2]) + 1
                k = nc[t].get((j, kk), 0)
                bound = 2 * g(k - 1) / (1 - g(k - 1)) * abs(a)
                if a != b and (a == 0.0 or abs(a - b) > bound):
                    fails.append("%s W2 popout%s.bin face %d of block %d entry %d: %r against %r (bound %.3e)" %
                                 (lab, t, fa["face"], fa["block"], idx, b, a, bound))
                    break
        print("  %s window %s: %d nonzero wall values at 1 rank, impacts per cell %s" %
              (lab, t, nonzero, dict(sorted(nc[t].items()))))
    for x in ("a", "b"):
        p = subprocess.run([sys.executable, "-B", os.path.join(TOOLS, "rank_compare.py"),
                            os.path.join(one[x], "OUTPUT"), os.path.join(many[x], "OUTPUT"), "--pop"],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        txt = p.stdout.decode()
        for l in txt.splitlines():
            if l:
                print("  %s leg %s rank_compare: %s" % (lab, x, l[:240]))
        if p.returncode != 0 or "[PASS] popout-%s.bin" % ("half" if x == "a" else "end") not in txt:
            fails.append("%s W3 leg %s: %s" % (lab, x, [l for l in txt.splitlines() if "FAIL" in l][:3]))
    # O: the merge's order: each snapshot and exit file byte for byte the 1-rank file (one rank keeps slot order = ID
    # order here); non-vacuous where a parcel of a lower ID than another of its group lies in a block of a higher rank
    nfile, nsame, inv = 0, 0, 0
    for x in ("a", "b"):
        for f in sorted(os.listdir(os.path.join(one[x], "OUTPUT"))):
            if not (f.startswith(("snapshot-", "outloc-")) and f.endswith(".bin")):
                continue
            fa, fb = os.path.join(one[x], "OUTPUT", f), os.path.join(many[x], "OUTPUT", f)
            nfile += 1
            if not os.path.isfile(fb) or open(fa, "rb").read() != open(fb, "rb").read():
                fails.append("%s O leg %s %s: not byte for byte the 1-rank file" % (lab, x, f))
            else:
                nsame += 1
            if f.startswith("snapshot-"):
                rows = ipf.read(fa)[1]
                own = [int(min(r["X"] / (LX / many["blocks"]), many["blocks"] - 1)) for r in rows]
                inv += sum(1 for i in range(len(rows)) for j in range(len(rows)) if rows[i]["group"] == rows[j]["group"]
                           and rows[i]["ID"] < rows[j]["ID"] and own[i] > own[j])
    print("  %s O: %d of %d snapshot and exit files byte for byte the 1-rank files; %d parcel pairs of one group "
          "whose lower ID lies on a higher rank" % (lab, nsame, nfile, inv))
    if not nfile or not inv:
        fails.append("%s O: %d files compared, %d inverted pairs (needs both > 0)" % (lab, nfile, inv))
    wall_block = one["blocks"]
    starters = {}
    for r in POP:
        starters.setdefault((r[0], r[1]), []).append(min(int(r[2] / (LX / wall_block)) + 1, wall_block))
    cross = [i for t in TAGS for i in ids[t] if starters[i[:2]][i[2] - 1] != wall_block]
    print("  %s: wall values in %d windows; %d impacts of parcels started in another block than the wall's; worst "
          "difference / bound %.3f" % (lab, nz_w, len(cross), worst))
    carried = 0
    for m in MATS:
        p = os.path.join(one["a"], "OUTPUT", "outloc-%s.bin" % m)
        carried += sum(1 for r in (ipf.read(p)[1] if os.path.isfile(p) else [])
                       if int(r["bc"]) == 301 and r["time"] > ends[0])
    print("  %s: %d impacts in the second window before the restart (carried by popout-half.bin)" % (lab, carried))
    if nz_w < 2 or not cross or not carried:
        fails.append("%s W4: wall values in %d windows, %d impacts across a rank face, %d carried by the file "
                     "(needs 2, 1 and 1)" % (lab, nz_w, len(cross), carried))


def snap_rows(path):
    """The parcel rows of a snapshot file (binary or text); None when the file does not read as one."""
    try:
        if path.endswith(".bin"):
            return len(ipf.read(path)[1])
        return sum(1 for l in open(path) if l.strip() and l.split()[0][0] in "-0123456789")
    except (ValueError, OSError, struct_error):
        return None


def empty_legs(mpiexec, flag, drv, root, fails):
    for case, pop, dt in (("E1", POP_E1, "1e-5"), ("E2", POP_E2, "1e-5"), ("E3", POP_E3, "1e-5")):
        for binary in (True, False):
            ext = ".bin" if binary else ".dat"
            ds = []
            for n in (1, 2):
                dd = os.path.join(root, "%s%s-n%d" % (case, ext, n))
                make(dd, 2, pop, binary)
                pre = [drv] + (["--owner", "0,1"] if n > 1 else [])
                rc, t = block_run.launch(mpiexec, flag, n if n > 1 else 0,
                                         pre + ["out", "1", dt, "1", "1", "number", "0", "0", "0", "OUTPUT/popout-e.bin"],
                                         dd, "run")
                if rc != 0 or (n > 1 and not block_run.witness(t, n)):
                    fails.append("%s%s at %d rank(s): exit %s, witness %s: %s" % (case, ext, n, rc, n == 1 or
                                 block_run.witness(t, n), block_run.stop_line(t)))
                if case == "E3" and n > 1:
                    hl = [l for l in t.splitlines() if "parcels handed over" in l]
                    ev = int(hl[-1].split("events ")[1].split(",")[0]) if hl else 0
                    print("  %s%s 2 ranks: %s" % (case, ext, hl[-1].strip() if hl else "no hand-over line"))
                    if ev < 2:
                        fails.append("%s%s: %d parcels handed over at the step's end, expected 2" % (case, ext, ev))
                ds.append(dd)
            if len(fails) and any(f.startswith(case + ext) for f in fails):
                continue
            for m in MATS:
                f = "snapshot-%s-1%s" % (m, ext)
                a, b = (os.path.join(d, "OUTPUT", f) for d in ds)
                if not (os.path.isfile(a) and os.path.isfile(b)):
                    fails.append("%s%s: %s missing at %s" % (case, ext, f, "1 rank" if not os.path.isfile(a) else
                                                             "2 ranks"))
                    continue
                na, nb = snap_rows(a), snap_rows(b)
                want = 0 if case == "E2" else sum(1 for r in pop if r[0] == m)
                same = open(a, "rb").read() == open(b, "rb").read()
                print("  %s%s %s: %s rows at 1 rank, %s at 2 (want %d), %s" % (case, ext, f, na, nb, want,
                                                                           "byte for byte" if same else "DIFFER"))
                if not same or na != want or nb != want:
                    fails.append("%s%s %s: %s / %s rows (want %d), byte for byte %s" % (case, ext, f, na, nb, want, same))
            p = subprocess.run([sys.executable, "-B", os.path.join(TOOLS, "rank_compare.py"),
                                os.path.join(ds[0], "OUTPUT"), os.path.join(ds[1], "OUTPUT"),
                                "--files", r"snapshot-.*\.(dat|bin)$"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            txt = p.stdout.decode()
            for l in txt.splitlines():
                print("  %s%s rank_compare: %s" % (case, ext, l[:200]))
            if p.returncode != 0:
                fails.append("%s%s rank_compare: %s" % (case, ext, [l for l in txt.splitlines() if "FAIL" in l][:3]))


def lost_leg(mpiexec, flag, drv, root, fails):
    ds, texts = [], []
    for n in (1, 2):
        dd = os.path.join(root, "L-n%d" % n)
        make(dd, 2, POP_L, binary=False, sym=True)
        pre = [drv] + (["--owner", "0,1"] if n > 1 else [])
        rc, t = block_run.launch(mpiexec, flag, n if n > 1 else 0,
                                 pre + ["out", "1", "1e-5", "2", "2", "number", "0", "0", "0", "OUTPUT/popout-l.bin"],
                                 dd, "run")
        if rc != 0 or (n > 1 and not block_run.witness(t, n)):
            fails.append("L at %d rank(s): exit %s: %s" % (n, rc, block_run.stop_line(t)))
            return
        ds.append(dd)
        texts.append(t)
    fa, fb = (os.path.join(d, "OUTPUT", "outloc-A.dat") for d in ds)
    if not (os.path.isfile(fa) and os.path.isfile(fb)):
        fails.append("L: outloc-A.dat missing (%s, %s)" % (os.path.isfile(fa), os.path.isfile(fb)))
        return
    rows = {}
    cols = None
    for line in open(fb):
        w = line.split()
        if w and w[0].lower().startswith("variables"):
            cols = [c.strip('"') for c in line.split("=", 1)[1].strip().split(",")]
        elif cols and w and w[0][0] in "-0123456789.":
            body = line.rstrip("\n")
            ws = exit_widths(body)
            if len(cols) != len(EXIT_W) or ws is None:
                fails.append("L: an exit row of %d characters for the layout's (%d columns, %d named): %s" %
                             (len(body), len(EXIT_W), len(cols), body))
                return
            ends = [sum(ws[:i + 1]) for i in range(len(ws))]
            w = [body[e - n:e].strip() for e, n in zip(ends, ws)]
            rows[int(w[cols.index("ID")])] = w
    hl = [l for l in texts[1].splitlines() if "parcels handed over" in l]
    ev = int(hl[-1].split("events ")[1].split(",")[0]) if hl else 0
    same = open(fa, "rb").read() == open(fb, "rb").read()
    print("  L 2 ranks: %s; exit records %s; %s" % (hl[-1].strip() if hl else "no hand-over line",
                                                    {i: (r[cols.index("bc")], r[5], r[7]) for i, r in rows.items()},
                                                    "byte for byte the 1-rank file" if same else "DIFFERS"))
    bc = {i: int(r[cols.index("bc")]) for i, r in rows.items()}
    if not same or bc.get(1) != 301 or bc.get(2) != 0 or ev < 1:
        fails.append("L: exit file %s, bc %r, %d hand-overs at a step's end" % ("equal" if same else "differs", bc, ev))


def exit_lines(path, fails, label):
    """The exit rows of a text exit file, each (line, its fields by the layout's widths, the column names)."""
    out, cols = [], None
    for line in open(path):
        w = line.split()
        if w and w[0].lower().startswith("variables"):
            cols = [c.strip('"') for c in line.split("=", 1)[1].strip().split(",")]
        elif cols and w and w[0][0] in "-0123456789.":
            body = line.rstrip("\n")
            ws = exit_widths(body)
            if len(cols) != len(EXIT_W) or ws is None:
                fails.append("%s: an exit row of %d characters for the layout's (%d columns, %d named): %s" %
                             (label, len(body), len(EXIT_W), len(cols), body))
                return None, cols
            ends = [sum(ws[:i + 1]) for i in range(len(ws))]
            out.append((body, [body[e - n:e].strip() for e, n in zip(ends, ws)]))
    return out, cols


def reread_leg(mpiexec, flag, drv, root, fails):
    da = os.path.join(root, "R-a")
    make(da, 2, POP_L[1:], binary=False, sym=True)
    rc, t = block_run.launch(mpiexec, flag, 0, [drv, "run", "1", "1e-5", "1", "OUTPUT/p2.bin"], da, "run")
    p2 = os.path.join(da, "OUTPUT", "p2.bin")
    if rc != 0 or not os.path.isfile(p2):
        fails.append("R a: exit %s, p2.bin %s: %s" % (rc, os.path.isfile(p2), block_run.stop_line(t)))
        return
    got = {}
    for tag, n, pop, args in (("b", 1, POP_L[1:], ["run", "1", "1e-5", "1", "OUTPUT/popout-r.bin", "p2.bin"]),
                              ("c1", 1, POP_L[:1], ["run", "1", "1e-5", "2", "OUTPUT/popout-r.bin", "--reread", "1",
                                                    "p2.bin"]),
                              ("c2", 2, POP_L[:1], ["run", "1", "1e-5", "2", "OUTPUT/popout-r.bin", "--reread", "1",
                                                    "p2.bin"])):
        dd = os.path.join(root, "R-" + tag)
        make(dd, 2, pop, binary=False, sym=True)
        shutil.copy(p2, os.path.join(dd, "p2.bin"))
        pre = [drv] + (["--owner", "0,1"] if n > 1 else [])
        rc, t = block_run.launch(mpiexec, flag, n if n > 1 else 0, pre + args, dd, "run")
        if rc != 0 or (n > 1 and not block_run.witness(t, n)):
            fails.append("R %s: exit %s: %s" % (tag, rc, block_run.stop_line(t)))
            return
        f = os.path.join(dd, "OUTPUT", "outloc-A.dat")
        if not os.path.isfile(f):
            fails.append("R %s: outloc-A.dat missing" % tag)
            return
        rows, cols = exit_lines(f, fails, "R " + tag)
        if rows is None:
            return
        got[tag] = (rows, cols)
    rb, cols = got["b"]
    ib, ia = cols.index("bc"), 7
    for tag in ("c1", "c2"):
        rc_, _ = got[tag]
        print("  R %s: %d exit records, bc %s, face area %s; the read parcel's record %s the oracle's" %
              (tag, len(rc_), [r[1][ib] for r in rc_], [r[1][ia] for r in rc_],
               "byte for byte" if len(rc_) == 2 and len(rb) == 1 and rc_[1][0] == rb[0][0] else "NOT"))
        if len(rb) != 1 or len(rc_) != 2:
            fails.append("R %s: %d records (want 2), the oracle %d (want 1)" % (tag, len(rc_), len(rb)))
            continue
        if rc_[1][0] != rb[0][0]:
            fails.append("R %s: the read parcel's record %r, the oracle's %r" % (tag, rc_[1][0], rb[0][0]))
        if int(rc_[0][1][ib]) != 301 or not float(rc_[0][1][ia]) > 0 or int(rc_[1][1][ib]) != 0:
            fails.append("R %s: records bc %s, face area %s (want 301 with a face area, then 0)" %
                         (tag, [r[1][ib] for r in rc_], [r[1][ia] for r in rc_]))


def main():
    mpiexec, flag, drv = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    root = os.path.join(HERE, "OUTPUT")
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root)
    fails = []
    for blocks, n in ((2, 2), (4, 4)):
        one = leg(mpiexec, flag, drv, root, "b%d-n1" % blocks, blocks, 1, fails)
        many = leg(mpiexec, flag, drv, root, "b%d-n%d" % (blocks, n), blocks, n, fails)
        if one["ok"] and many["ok"]:
            compare(one, many, fails)
    empty_legs(mpiexec, flag, drv, root, fails)
    lost_leg(mpiexec, flag, drv, root, fails)
    reread_leg(mpiexec, flag, drv, root, fails)
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] ta-rank-wall: the wall files and windows at 2 and 4 ranks within the summation bound of the 1-rank "
          "run's; the merged snapshot of an empty shard, of no parcel and after a hand-over byte for byte the 1-rank "
          "file")


if __name__ == "__main__":
    main()

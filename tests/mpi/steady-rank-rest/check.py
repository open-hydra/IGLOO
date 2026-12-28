#!/usr/bin/env python3
"""mpi-steady-rank-rest: steady block mode with the Eulerian field of drops that come to rest, one across the rank face.

    check.py <mpiexec> <numproc-flag> <blocksweep>

Deck: tools/make_box_case.py --blocks 2 --no-inlet --ug 0 (the gas at rest, 600 K; the rank face at x = 0.075 m),
evaporation/euler-at-rest's input.ini (`out-file = ALL`, gas order 1, `mollify = off`, Stokes drag, the Stokes heat
law, the d2 law with Stefan blowing: an 80 um drop at 300 K keeps its temperature and d^2 falls linearly, whatever its
speed) with two database streams of 1e-4 kg/s: A at (61.5925, 13.7, 36.37) mm along +x at 1 m/s, in block 1: Stokes
drag slows it as v = s (1 - t/t_life)^a, a = t_life/tau0 = 1.70, so it stops after s t_life/(a + 1) = 36.7 mm,
in block 2; B at rest at (103.7, 26.37, 36.37) mm, in block 2: its path is exactly zero, its segments deposit count
and mass by residence time (a segment with no path). Both streams are pinned on rank 0: B is handed at time 0, A at
the rank face; K = 1, two hand-overs per sweep. `blocksweep --gas INPUT/solfile.tec --deposits --sweeps 3` at 1 rank
and at 2 ranks (map 0,1), 1 thread.
  conv  sweeps 2 and 3 at 2 ranks against the 1-rank sweeps (tools/steady_rank.py, compare: every particle file, the
        source field and the Eulerian field per cell; the hand-over line 2 x 3 = 6)
  Z     each drop's field against the d2 law (evaporation/euler-at-rest's closed forms), every sweep at 1 rank and
        sweeps 2 and 3 at 2 ranks, each drop's cells by its row (A: j = 2, B: j = 3): sum n_p V = npdot t_exit to
        1e-12 + 1e-8 (the exit time's 9 digits) and sum rho_p V = npdot (2/5) m0 t_life (1 - (1 - t_exit/t_life)^2.5)
        to 1e-8, t_exit the drop's exit record; B's field in one cell, A's in cells of both blocks.
  S     a drop without evaporation that crosses the face and comes to rest beyond it (the deck with `evaporation =
        none`, one stream: 10 um at (74, 13.7, 36.37) mm along +x at 2 m/s; Stokes: tau = rho_p d^2 / (18 mu) =
        0.910 ms, it stops tau 2 m/s = 1.82 mm on, at x = 75.82 mm in block 2, and moves less than 1e-20 m per segment
        after tau ln(tau v0 / 1e-20) = 36 ms; it ends at rest, at 218 ms): the legs by the conv rules; its field,
        every sweep at 1 rank and sweeps 2 and 3 at 2 ranks: sum n_p V = npdot t_exit as Z, sum rho_p V = mdot t_exit
        to 1e-8 (its mass holds), in cells of both blocks; its exit record's x within 1e-6 m of x0 + tau v0 (the text
        file's 6 decimals)."""
import math
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import block_run  # noqa: E402
import datcols  # noqa: E402
import make_box_case as mbc  # noqa: E402
import steady_rank as sr  # noqa: E402

GAS = dict(mbc.GAS_VARS)
TG, KG, CPG = GAS["T"], GAS["KL"], GAS["GAM"] * GAS["R"] / (GAS["GAM"] - 1.0)
_prop = open(os.path.join(sr.TESTS, "common", "properties.dat")).read().split("\n")[4].split()
RHO_P = float(_prop[2])
D0, MDOT, T0, LV = 80e-6, 1e-4, 300.0, 2.0e5
ROW = {1: 2, 2: 3}                 # each stream's ID and its cells' row j (y = 13.7 mm and 26.37 mm, rows of 10 mm)
TOL_SUM, TOL_INT = 1e-12, 1e-8
DS, XS, VS, FACE = 10e-6, 0.074, 2.0, 0.075   # leg S: the drop's diameter, start, speed; the rank face


def case():
    rep = (("x     = 0.0615925\n", "x     = 0.0615925 0.1037\n"),
           ("y     = 0.02637\n", "y     = 0.0137 0.02637\n"),
           ("up    = 0.0\n", "up    = 1.0 0.0\n"))
    return sr.Case("steady-rank-rest", "evaporation/euler-at-rest", 2, "0,1", 1, sweeps=3, K=1, K4=None,
                   gen=["--no-inlet", "--ug", "0"], replace=rep, k_rule=False, handed=6)


def stop_case():
    rep = (("x     = 0.0615925\n", "x     = %r\n" % XS), ("y     = 0.02637\n", "y     = 0.0137\n"),
           ("up    = 0.0\n", "up    = %r\n" % VS), ("diam  = 80.0e-6\n", "diam  = %r\n" % DS),
           ("evaporation         = d2-law\n", "evaporation         = none\n"))
    return sr.Case("steady-rank-rest-stop", "evaporation/euler-at-rest", 2, "0,1", 1, sweeps=3, K=1, K4=None,
                   gen=["--no-inlet", "--ug", "0"], replace=rep, k_rule=False, handed=3)


def stopped(lg, s, fails):
    tag = sr.sweep_tag(s)
    fld = field(os.path.join(lg["dir"], "OUTPUT", "euler1%s.tec" % tag))
    ex = {int(r["ID"]): r for r in datcols.rows(os.path.join(lg["dir"], "OUTPUT", "outloc-A%s.dat" % tag))}
    if 1 not in ex:
        fails.append("S %s sweep %d: no exit record" % (lg["tag"], s))
        return
    te, xe = ex[1]["time"], ex[1]["X"]
    m0 = RHO_P * math.pi / 6.0 * DS ** 3
    xs = XS + VS * RHO_P * DS ** 2 / (18.0 * GAS["MIL"])
    cells = {c: v for c, v in fld.items() if v[1] != 0.0}
    nv = sum(v[0] * v[2] for v in cells.values())
    mv = sum(v[0] * v[1] for v in cells.values())
    blocks = sorted(set(c[0] for c in cells))
    print("  S %s sweep %d: t_exit %.9e s at x %.6f m (x0 + tau v0 %.6f), sum n_p V / npdot t_exit - 1 = %.2e, "
          "sum rho_p V / mdot t_exit - 1 = %.2e, %d cells in blocks %s" %
          (lg["tag"], s, te, xe, xs, nv / (MDOT / m0 * te) - 1.0, mv / (MDOT * te) - 1.0, len(cells), blocks))
    if not abs(nv - MDOT / m0 * te) <= (TOL_SUM + 1e-8) * MDOT / m0 * te:
        fails.append("S %s sweep %d: sum n_p V %.12e, npdot t_exit %.12e" % (lg["tag"], s, nv, MDOT / m0 * te))
    if not abs(mv / (MDOT * te) - 1.0) <= TOL_INT:
        fails.append("S %s sweep %d: sum rho_p V %.12e, mdot t_exit %.12e" % (lg["tag"], s, mv, MDOT * te))
    if blocks != [1, 2] or not (xe > FACE and abs(xe - xs) <= 1e-6):
        fails.append("S %s sweep %d: the field in blocks %s, the exit at x %r (x0 + tau v0 %r)" %
                     (lg["tag"], s, blocks, xe, xs))


def d2law():
    bt = CPG * (TG - T0) / LV
    m0 = RHO_P * math.pi / 6.0 * D0 ** 3
    return m0, MDOT / m0, D0 ** 2 / (8.0 * KG * math.log(1.0 + bt) / (CPG * RHO_P))


def field(path):
    """{(block, i, j, k): (volume, rho_p, n_p)} of an Eulerian field file (a box: each cell's volume from its nodes)."""
    out, lines = {}, open(path).read().splitlines()
    zones = [n for n, l in enumerate(lines) if l.strip().upper().startswith("ZONE")]
    for b, zl in enumerate(zones, 1):
        I, J, K = (int(re.search(r"\b%s\s*=\s*(\d+)" % a, lines[zl]).group(1)) for a in "IJK")
        nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
        end = zones[b] if b < len(zones) else len(lines)
        vals = [float(v) for l in lines[zl + 1:end] for v in l.split()]
        assert len(vals) == 3 * nn + 6 * nc, (path, len(vals), nn, nc)
        x, y, z = (vals[a * nn:(a + 1) * nn] for a in range(3))

        def node(c, i, j, k):
            return c[i + I * (j + J * k)]
        for k in range(K - 1):
            for j in range(J - 1):
                for i in range(I - 1):
                    vol = ((node(x, i + 1, j, k) - node(x, i, j, k)) * (node(y, i, j + 1, k) - node(y, i, j, k)) *
                           (node(z, i, j, k + 1) - node(z, i, j, k)))
                    c = i + (I - 1) * (j + (J - 1) * k)
                    out[(b, i + 1, j + 1, k + 1)] = (vol, vals[3 * nn + c], vals[3 * nn + 5 * nc + c])
    return out


def closed(lg, s, fails):
    tag = sr.sweep_tag(s)
    fld = field(os.path.join(lg["dir"], "OUTPUT", "euler1%s.tec" % tag))
    ex = {int(r["ID"]): r["time"] for r in datcols.rows(os.path.join(lg["dir"], "OUTPUT", "outloc-A%s.dat" % tag))}
    m0, npdot, tl = d2law()
    for pid, j in sorted(ROW.items()):
        cells = {c: v for c, v in fld.items() if c[2] == j and v[1] != 0.0}
        nv = sum(v[0] * v[2] for v in cells.values())
        mv = sum(v[0] * v[1] for v in cells.values())
        te = ex.get(pid)
        if te is None:
            fails.append("Z %s sweep %d: no exit record of stream %d" % (lg["tag"], s, pid))
            continue
        mref = npdot * 0.4 * m0 * tl * (1.0 - max(0.0, 1.0 - te / tl) ** 2.5)
        blocks = sorted(set(c[0] for c in cells))
        print("  Z %s sweep %d stream %d: t_exit %.9e s (t_life %.9e), sum n_p V / npdot t_exit - 1 = %.2e, "
              "sum rho_p V / closed form - 1 = %.2e, %d cells in blocks %s" %
              (lg["tag"], s, pid, te, tl, nv / (npdot * te) - 1.0, mv / mref - 1.0, len(cells), blocks))
        if not abs(nv - npdot * te) <= (TOL_SUM + 1e-8) * npdot * te:
            fails.append("Z %s sweep %d stream %d: sum n_p V %.12e, npdot t_exit %.12e" % (lg["tag"], s, pid, nv,
                                                                                         npdot * te))
        if not abs(mv / mref - 1.0) <= TOL_INT:
            fails.append("Z %s sweep %d stream %d: sum rho_p V %.12e against the d2 law's %.12e" %
                         (lg["tag"], s, pid, mv, mref))
        if blocks != ([1, 2] if pid == 1 else [2]) or (pid == 2 and len(cells) != 1):
            fails.append("Z %s sweep %d stream %d: the field in %d cells of blocks %s" % (lg["tag"], s, pid,
                                                                                        len(cells), blocks))


def main():
    mpiexec, flag, drv = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    c = case()
    root = os.path.join(sr.TESTS, "mpi", "steady-rank-rest", "OUTPUT")
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root)
    fails = []
    a = sr.leg(c, mpiexec, flag, drv, "b2-n1", 2, 1, None, root)
    b = sr.leg(c, mpiexec, flag, drv, "b2-n2", 2, 2, "0,1", root)
    for lg, n in ((a, 1), (b, 2)):
        print("  leg %s: exit %s, witness %s" % (lg["tag"], lg["rc"], block_run.witness(lg["text"], n)))
        if lg["rc"] != 0 or not block_run.witness(lg["text"], n):
            fails.append("leg %s: exit %s: %s" % (lg["tag"], lg["rc"], block_run.stop_line(lg["text"])))
    if not fails:
        sr.compare(c, a, b, c.K, fails)
        for s in range(1, c.sweeps + 1):
            closed(a, s, fails)
            if s > c.K:
                closed(b, s, fails)
    e = stop_case()
    sa = sr.leg(e, mpiexec, flag, drv, "S-b2-n1", 2, 1, None, root)
    sb = sr.leg(e, mpiexec, flag, drv, "S-b2-n2", 2, 2, "0,1", root)
    ok = True
    for lg, n in ((sa, 1), (sb, 2)):
        print("  leg %s: exit %s, witness %s" % (lg["tag"], lg["rc"], block_run.witness(lg["text"], n)))
        if lg["rc"] != 0 or not block_run.witness(lg["text"], n):
            fails.append("leg %s: exit %s: %s" % (lg["tag"], lg["rc"], block_run.stop_line(lg["text"])))
            ok = False
    if ok:
        sr.compare(e, sa, sb, e.K, fails)
        for s in range(1, e.sweeps + 1):
            stopped(sa, s, fails)
            if s > e.K:
                stopped(sb, s, fails)
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] steady-rank-rest: sweeps 2 and 3 at 2 ranks are the 1-rank sweeps; each drop's field holds the d2 "
          "law's count and mass, the stopped drop's its residence")


if __name__ == "__main__":
    main()

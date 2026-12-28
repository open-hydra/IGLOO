#!/usr/bin/env python3
"""ta-rank-wedge: the time-accurate step on a two-block axisymmetric wedge in block mode, at 1 and 2 ranks x 1 thread.

Leg A, the walk across the block connection, sector planes and a wall: deck L2 of step-wedge-wall
(tools/make_wedge_case.py --nx 20 --nr 8 --lx 2.0 --blocks 2, face 4 retagged 300; the blocks joined by a 101 face at
x = 1), Stokes drag, gas order 1, the parcels of its legs n1 (one stage) and fn2 (two stages), `run p 0.05 1`, map
0,1. Their ends, by step-wedge-wall's closed form of those legs (block 2 both): n1 walks past x = 1, 7 sector planes
and a mirror; fn2's stage-2 lookup lands in block 2 (a stage hand-over) and its walk passes x = 1 and 4 planes.
  W1  each rank count's PARCEL line (the rank logs merged) against those ends: 1e-12 m, 1e-12 m/s, block 2
  W2  rank_compare.py --pop, 2 ranks against one: exact; W3 the hand-over count: n1 events >= 1, fn2 stages >= 1,
      no hand-over line with the steady sweeps' most of one parcel
Leg B, a release on a wedge inlet in a block rank 0 does not own, swirl on: deck W2 (make_wedge_case.py --nx 4 --nr 8
--lx 0.04 --omega 5 --blocks 2), block 1's face-1 cells 402 (gp 0.5 kg/s/m^2, |v| 1 m/s along x, radius 5.945e-5 m,
Dirac), Stokes drag (density 1800, tau 0.0785 s), NoHeat, gas order 1, parcels-per-cell 3, `run 3 1e-4 500`, maps
one rank and 1,0. The axial slip is 0 (gas and parcels at 1 m/s along x), so inj_tools.release_train is the train:
152 releases (19 per site from step 26 every 25, IDs by the cell rule), 32 exits; the site rates gp A_j,
A_j = (r_(j+1)^2 - r_j^2) sin(delta/2) cos(delta/2).
  J1  (each layout) the release record against the train: count, clock (1e-12), ID, M (1e-12); the exit record's IDs;
      every INJ line: released + pending = the summed rates x t (1e-12)
  J2  2 ranks against one: injection-A.bin byte for byte, rank_compare.py --pop exact (outloc-A.bin, popout-end.bin),
      the INJ lines equal as text
  J3  the books: each STEP line within 2 g(n_p - 1) A / (1 - g(n_p - 1)) (A of BOOKABS), the ANG line's parcel
      column within 2 g(2 n_p) A_ang / (1 - g(2 n_p)) (A_ang the last BOOKABS column), its gas column by
      tools/deposit_check.py --ang (rmax 0.99 m)
  J4  the hand-over count a + b >= 96, the parcels of the train that pass x = 0.02 by step 500
Usage: check.py <mpiexec> <numproc-flag> <stepdrive>"""
import math
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "..", "tools")
sys.path.insert(0, TOOLS)
import block_run  # noqa: E402
import inj_tools as it  # noqa: E402
import step_tools as st  # noqa: E402
import wedge_tools as wt  # noqa: E402

TESTS = os.path.join(HERE, "..", "..")
U = 2.0 ** -53
LEGS_A = (("n1", 1, [0.9920635896984242, 0.9762390245966219, -0.0028462696635187562],
           [2.294785009381998, 0.23624387917366807, 2.342354677820003],
           [1.10680284016752, 0.98604085604064, -0.00669411849936115],
           [2.26241538414745, -0.349806402184502, 2.27330364301466], "events"),
          ("fn2", 2, [0.9734619076949593, 0.6071377351003315, -0.003007386492904256],
           [1.689465308779929, -0.12176296313123446, 0.9551018939367882],
           [1.05750425731597, 0.602747154347608, 0.00219058560251877],
           [1.67244413396942, -0.0533785826262952, 0.940693243991065], "stages"))
NRB, LXB, DT, NSTEP, GP = 8, 0.04, 1e-4, 500, 0.5
DRB = (wt.R1 - wt.R0) / NRB
AREA = [((wt.R0 + (j + 1) * DRB) ** 2 - (wt.R0 + j * DRB) ** 2) * math.sin(0.5 * wt.DELTA) * math.cos(0.5 * wt.DELTA)
        for j in range(NRB)]


def g(k):
    return k * U / (1.0 - k * U) if k > 0 else 0.0


def gen(path, args, fails):
    os.makedirs(path, exist_ok=True)
    p = subprocess.run([sys.executable, "-B", os.path.join(TOOLS, "make_wedge_case.py"), path] + args,
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, universal_newlines=True)
    if p.returncode != 0:
        fails.append("make_wedge_case.py %s exits %d: %s" % (" ".join(args), p.returncode, p.stderr.strip()[-300:]))
        return False
    for f, src in (("phase.txt", os.path.join(TESTS, "common", "phase.txt")),
                   ("properties.dat", os.path.join(TESTS, "standard", "swirl-wedge", "INPUT", "properties.dat"))):
        shutil.copy(src, os.path.join(path, f))
    return True


def handed(text):
    w = [l for l in text.splitlines() if "block mode: parcels handed over" in l]
    if not w:
        return None
    x = w[-1].replace("(", " ").replace(")", " ").replace(",", " ").split()
    return int(x[x.index("stages") + 1]), int(x[x.index("events") + 1])


def steady_suffix(text):
    """The hand-over lines that carry the steady sweeps' most of one parcel (none in a time-accurate run)."""
    return [l.strip() for l in text.splitlines() if "block mode: parcels handed over" in l and "most of one" in l]


def rank_compare(a, b, want, label, fails):
    p = subprocess.run([sys.executable, "-B", os.path.join(TOOLS, "rank_compare.py"), a, b, "--pop"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    txt = p.stdout.decode()
    print("  %s rank_compare: %s" % (label, " | ".join(l for l in txt.splitlines() if l)[:300]))
    if p.returncode != 0 or "[PASS] %s" % want not in txt:
        fails.append("%s: rank_compare --pop: %s" % (label, [l for l in txt.splitlines() if "FAIL" in l][:3]))


def leg_a(mpiexec, flag, drv, root, fails):
    deck = os.path.join(root, "deck-L2")
    if not gen(deck, ["--nx", "20", "--nr", "8", "--lx", "2.0", "--blocks", "2"], fails):
        return
    if wt.retag(deck, 4, 301, 300) != 20:
        fails.append("A: the L2 deck's outer face not retagged 300 in 20 records")
        return
    for name, p, x0, v0, xe, ve, kind in LEGS_A:
        dirs = {}
        for n in (1, 2):
            dd = wt.write_leg(os.path.join(root, "%s-n%d" % (name, n)), "leg A %s" % name, [(x0, v0, 1.0)],
                              deck=deck, order=1)
            args = [drv] + (["--owner", "0,1"] if n == 2 else []) + ["run", str(p), "0.05", "1",
                                                                     "OUTPUT/popout-end.bin"]
            rc, text = block_run.launch(mpiexec, flag, n if n > 1 else 0, args, dd, "run")
            if rc != 0 or not block_run.witness(text, n):
                fails.append("A %s %d ranks: exit %d, witness %s: %s" % (name, n, rc, block_run.witness(text, n),
                                                                        block_run.stop_line(text)))
                continue
            logs = [os.path.join(dd, "OUTPUT", "step-log.txt")] if n == 1 else \
                [os.path.join(dd, "OUTPUT", "step-log.rank%d.txt" % r) for r in range(n)]
            par = [q for lg in logs for q in st.parse_log(open(lg).read().splitlines())["PARCEL"]]
            if len(par) != 1:
                fails.append("W1 %s %d ranks: %d PARCEL lines, expected 1" % (name, n, len(par)))
                continue
            q = par[0]
            dx = max(abs(a - b) for a, b in zip(q["x"], xe))
            dv = max(abs(a - b) for a, b in zip(q["v"], ve))
            print("  A %s %d ranks: block %d, |x - x_e| %.1e m, |v - v_e| %.1e m/s, handed %s" %
                  (name, n, q["block"], dx, dv, handed(text)))
            if dx > 1e-12 or dv > 1e-12 or q["block"] != 2:
                fails.append("W1 %s %d ranks: block %d, x %r, v %r (expected block 2, %r, %r)" %
                             (name, n, q["block"], q["x"], q["v"], xe, ve))
            if n == 2:
                h = handed(text)
                if h is None or (h[0] if kind == "stages" else h[1]) < 1:
                    fails.append("W3 %s: hand-overs %s, expected %s >= 1" % (name, h, kind))
                if steady_suffix(text):
                    fails.append("W3 %s: a time-accurate hand-over line with the steady count: %s" %
                                 (name, steady_suffix(text)[-1]))
            dirs[n] = dd
        if len(dirs) == 2:
            rank_compare(os.path.join(dirs[1], "OUTPUT"), os.path.join(dirs[2], "OUTPUT"), "popout-end.bin",
                         "W2 " + name, fails)


def books(la, lb, fails):
    sa, sb = [l.split() for l in la if l.startswith("STEP ")], [l.split() for l in lb if l.startswith("STEP ")]
    ka = [l.split() for l in la if l.startswith("BOOKABS ")]
    aa = {int(l.split()[1]): float(l.split()[2]) for l in la if l.startswith("ANG ")}
    ab = {int(l.split()[1]): float(l.split()[2]) for l in lb if l.startswith("ANG ")}
    if len(sa) != NSTEP or len(sb) != NSTEP or len(ka) != NSTEP + 1 or sorted(aa) != sorted(ab) or not aa:
        fails.append("J3: %d and %d STEP lines, %d BOOKABS lines, ANG steps %d / %d" % (len(sa), len(sb), len(ka),
                                                                                       len(aa), len(ab)))
        return
    wb, wa = 0.0, 0.0
    for s in range(NSTEP):
        A = [float(v) for v in ka[s + 1][3:9]]
        npl = int(ka[s + 1][2])
        for c in range(5):
            bound = 2 * g(npl - 1) * A[c] / (1 - g(npl - 1))
            d = abs(float(sa[s][4 + c]) - float(sb[s][4 + c]))
            if d > bound:
                fails.append("J3 step %d book %d: %.3e > %.3e" % (s + 1, c, d, bound))
                return
            wb = max(wb, d / bound if bound else 0.0)
        bound = 2 * g(2 * npl) * A[5] / (1 - g(2 * npl))
        d = abs(aa[s + 1] - ab[s + 1])
        if d > bound:
            fails.append("J3 step %d ANG parcel column: %.3e > %.3e" % (s + 1, d, bound))
            return
        wa = max(wa, d / bound if bound else 0.0)
    print("  J3 books: worst |S_n - S_1| / bound %.3f; ANG parcel column %.3f" % (wb, wa))


def leg_b(mpiexec, flag, drv, root, fails):
    deck = os.path.join(root, "deck-W2")
    if not gen(deck, ["--nx", "4", "--nr", "8", "--lx", "0.04", "--omega", "5", "--blocks", "2"], fails):
        return
    wt.inlet403(deck, "   5.00000E-01   1.00000E+00   0.00000E+00   0.00000E+00   3.50000E+02   5.94500E-05"
                      "   0.00000E+00   Dirac   0.00000E+00")
    if wt.retag(deck, 1, 403, 402) != NRB:
        fails.append("B: %d face-1 records retagged 402, expected %d" % (wt.retag(deck, 1, 402, 402), NRB))
        return
    want, wext = it.release_train(4, list(range(NRB)), 3, [DT] * NSTEP, [GP * a for a in AREA], v=1.0, lx=LXB)
    cross = sum(1 for w in want if w["step"] + 199 <= NSTEP)
    if (len(want), max(w["ID"] for w in want), len(wext), min(w["step"] for w in wext), cross) != (152, 152, 32, 425,
                                                                                                    96):
        fails.append("B: the train %d releases, lastID %d, %d exits from step %d, %d past x = 0.02 (expected 152, "
                     "152, 32, 425, 96)" % (len(want), max(w["ID"] for w in want), len(wext),
                                            min(w["step"] for w in wext), cross))
    rate = GP * sum(AREA)
    res = {}
    for n in (1, 2):
        dd = it.write_case(os.path.join(root, "W2-n%d" % n), deck, "leg B", drag="Stokes", bc="parcels-per-cell = 3")
        args = [drv] + (["--owner", "1,0"] if n == 2 else []) + ["--bookabs", "--deposits", "run", "3", repr(DT),
                                                                 str(NSTEP), "OUTPUT/popout-end.bin"]
        rc, text = block_run.launch(mpiexec, flag, n if n > 1 else 0, args, dd, "run")
        if rc != 0 or not block_run.witness(text, n):
            fails.append("B %d ranks: exit %d, witness %s: %s" % (n, rc, block_run.witness(text, n),
                                                                 block_run.stop_line(text)))
            continue
        log = open(os.path.join(dd, "OUTPUT", "step-log.txt")).read().splitlines()
        got = sorted(it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin")), key=lambda r: (r["time"], r["ID"]))
        wsort = sorted(want, key=lambda w: (w["t"], w["ID"]))
        bad = [w["ID"] for r, w in zip(got, wsort) if r["ID"] != w["ID"] or it.rel(r["time"], w["t"]) > 1e-12 or
               it.rel(r["M"], w["M"]) > 1e-12]
        ext = sorted(r["ID"] for r in it.rows(os.path.join(dd, "OUTPUT", "outloc-A.bin")))
        inj = {int(w.split()[1]): [float(x) for x in w.split()[2:]] for w in log if w.startswith("INJ ")}
        badi = [k for k in range(1, NSTEP + 1) if it.rel(inj.get(k, [math.nan] * 6)[0] + inj.get(k, [math.nan] * 6)[5],
                                                         rate * DT * k) > 1e-12 or k not in inj]
        print("  J1 %d ranks: %d releases (%d off), %d exits, INJ lines off %d; handed %s" %
              (n, len(got), len(bad), len(ext), len(badi), handed(text)))
        if len(got) != len(want) or bad or ext != sorted(w["ID"] for w in wext) or badi:
            fails.append("J1 %d ranks: %d releases (%d off, first %s), exits %d (expected %d), INJ steps off %s" %
                         (n, len(got), len(bad), bad[:1], len(ext), len(wext), badi[:3]))
        res[n] = (dd, log, text)
    if len(res) != 2:
        return
    (d1, l1, t1), (d2, l2, t2) = res[1], res[2]
    it.same_bytes(os.path.join(d1, "OUTPUT", "injection-A.bin"), os.path.join(d2, "OUTPUT", "injection-A.bin"), "J2",
                  fails)
    rank_compare(os.path.join(d1, "OUTPUT"), os.path.join(d2, "OUTPUT"), "popout-end.bin", "J2", fails)
    if [l for l in l1 if l.startswith("INJ ")] != [l for l in l2 if l.startswith("INJ ")]:
        fails.append("J2: the INJ lines differ from the one-rank run's")
    books(l1, l2, fails)
    p = subprocess.run([sys.executable, "-B", os.path.join(TOOLS, "deposit_check.py"),
                        os.path.join(d1, "OUTPUT", "deposits.txt"), os.path.join(d2, "OUTPUT", "deposits.txt"),
                        "--ang", os.path.join(d1, "OUTPUT", "step-log.txt"), os.path.join(d2, "OUTPUT", "step-log.txt"),
                        "--rmax", repr(wt.R1), "--dt", repr(DT)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out = p.stdout.decode().strip().splitlines()
    print("  J3 deposit_check --ang: %s" % (out or [""])[-1][:200])
    if p.returncode != 0:
        fails.append("J3 deposit_check --ang: %s" % [l for l in out if "FAIL" in l][:3])
    h = handed(t2)
    if h is None or h[0] + h[1] < 96:
        fails.append("J4: hand-overs %s, expected stages + events >= 96" % (h,))
    if steady_suffix(t2):
        fails.append("J4: a time-accurate hand-over line with the steady count: %s" % steady_suffix(t2)[-1])


def main():
    mpiexec, flag, drv = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    root = os.path.join(HERE, "OUTPUT")
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root)
    fails = []
    leg_a(mpiexec, flag, drv, root, fails)
    leg_b(mpiexec, flag, drv, root, fails)
    it.finish(fails, "ta-rank-wedge", "the wedge walk and a wedge release train at 2 ranks: the closed forms and the "
                                      "one-rank files")


if __name__ == "__main__":
    main()

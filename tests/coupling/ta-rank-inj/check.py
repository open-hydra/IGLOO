#!/usr/bin/env python3
"""ta-rank-inj: time-accurate injection in block mode, against the closed forms of its ballistic box and against the
one-rank run.

Deck: tools/make_box_case.py --nx 8 --ny 2 --nz 2 --kv 1 --kt 1 --blocks 4 --inlet-last --families 2 --law 2.5
RosinRammler, every inlet record rewritten by (block, face, m, n, family) (inj_tools.rewrite_inlets_bf): block 1
face 1 cells (1,1), (1,2) and block 4 face 2 cells (2,1), (2,2) are 402 (family 1: gp 0.5 kg/s/m^2, |v| 10, 5, 10,
4 m/s; family 2: gp 0.25, |v| 8, 6, 7, 5; along the inward normal, 600 K, the record's radius and law), the other
inlet cells 400; phase.txt `A 2`; inj_tools.INI (NoDrag, NoHeat, binary particle files), parcels-per-cell = 3; the
gas at 10 m/s along +x; `stepdrive --bookabs run 3 1e-4 400 OUTPUT/popout-end.bin`, 1 thread. Maps: one rank;
2 ranks 1,0,0,1 (both site blocks on rank 1); 4 ranks 3,0,1,2 (the gathered columns arrive rank 2's first).
The oracle (train below): per step the release test on the state at its start (pending > 0, own-born parcels in the
site's cell <= N, clock - last >= tau_res / (N + 1) (1 - 1e-12), tau_res = (dx - eps) / |v|), the whole pending
mass released, pending += gp A dt; each parcel at its release velocity; IDs base + s + 4 k, base 0.

    check.py <mpiexec> <numproc-flag> <stepdrive> train|restart|stop|face

train    (each layout) T1 the release record against the oracle: count, clock (1e-12), site's point, ID, M (1e-12),
         d_p by its ID's stream (1e-13), velocity (1e-11); T2 the exit record's IDs and M; T3 every INJ line:
         released + pending = the sites' inflow (1e-12); T4 popout-end.bin: version 4, bases 0, lastIDs, the
         in-flight IDs; (2 and 4 ranks against one) S1 injection-A.bin byte for byte, S2 rank_compare.py --pop exact
         (outloc-A.bin, popout-end.bin), S3 the INJ lines equal as text, S4 the books (STEP within
         2 g(n_p - 1) A / (1 - g(n_p - 1)), A of BOOKABS), S5 the hand-over count a + b >= the oracle's rank-face
         crossings at step ends, S6 the exit file in the order output-files.md gives: in block mode step after step,
         each step's records by group, then ID, the one-rank file's records reordered so; one rank (no block mode)
         step after step, by group (within a group by slot); non-vacuity: a step whose records lie in two ranks'
         blocks, and a step of the one-rank file whose IDs are not in order
face     see leg_face; S6 as in train
restart  R1 200 steps on 2 ranks (popout-half.bin), 200 more on 4 from it: the release and exit records of the
         continuation = the one-rank run's rows after the half time, its popout-end.bin by rank_compare --pop, its INJ
         lines the one-rank lines of steps 201-400; R2 (refuse) the one-rank popout-end.bin continued on 2 ranks by
         the deck with block 4 face 2 cell (2,2) a 400 cell: the stop line, non-zero exit; R3 (refuse-one)
         `--pop-rank 1 <path> readstate popout-end.bin` on 2 ranks, <path> missing, then a copy cut inside group 1's
         slots: exit 0, rank 0's READ reason the other rank's refusal, its BASE lines idBase = lastID, rank 1's own
         reason (and on the cut file its group-1 lastID 315 and bases at lastID)
stop     a 2-rank half file with group 1's lastID and idBase at 2^63 - 2, continued on 2 ranks: non-zero exit within
         RUN_TIMEOUT, rank 1's ABORT line with the 64-bit limit
RUN_TIMEOUT: 300 s (a leg runs in seconds; a rank left waiting in a collective ends there)."""
import math
import os
import re
import shutil
import struct
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "..", "tools")
sys.path.insert(0, TOOLS)
import block_run  # noqa: E402
import inj_tools as it  # noqa: E402
import step_tools as st  # noqa: E402

RUN_TIMEOUT = 300
U = 2.0 ** -53
LX, LY, LZ, NX = 0.15, 0.05, 0.05, 8
DX = LX / NX
EPS = it.EPS_PIN
A = (LY / 2) * (LZ / 2)
DT, NSTEP, N = 1e-4, 400, 3
SITES = [(1, 1, 1, 1), (1, 1, 1, 2), (4, 2, 2, 1), (4, 2, 2, 2)]
PAY = {1: [(0.5, 10.0), (0.5, 5.0), (0.5, 10.0), (0.5, 4.0)],
       2: [(0.25, 8.0), (0.25, 6.0), (0.25, 7.0), (0.25, 5.0)]}
RP = {1: 5.945e-6, 2: 2 * 5.945e-6}
MAPS = {1: None, 2: "1,0,0,1", 4: "3,0,1,2"}
MAPL = {1: [0, 0, 0, 0], 2: [1, 0, 0, 1], 4: [3, 0, 1, 2]}
STOP = (" [IGLOO rank 1] ABORT: IGLOO: time-accurate injection: material A group 1 has released parcel IDs up to "
        "the largest one, 9223372036854775807 (parcel IDs are 64-bit integers)")
REFUSE = " [FAIL] IGLOO: the population file popout-end.bin: material A group 1 holds 4 injection sites, the run 3"
OTHER = "IGLOO: read_population: another rank could not read popout-end.bin"


def g(k):
    return k * U / (1.0 - k * U) if k > 0 else 0.0


def block_of(x):
    return min(NX - 1, max(0, int(x / DX))) // 2 + 1


def train(gr, nstep=NSTEP):
    pend, last, nrel = [0.0] * 4, [0.0] * 4, [0] * 4
    par, rel, ext, t = [], [], [], 0.0
    cross = {n: 0 for n in MAPL}
    for k in range(1, nstep + 1):
        own = [0] * 4
        for p in par:
            if (p["s"] < 2 and p["x"] < DX) or (p["s"] >= 2 and p["x"] > LX - DX):
                own[p["s"]] += 1
        for s in range(4):
            v = PAY[gr][s][1]
            tres = (DX - EPS) / v
            if pend[s] > 0.0 and own[s] <= N and t - last[s] >= tres / (N + 1) * (1.0 - 1e-12):
                ID = (s + 1) + 4 * nrel[s]
                nrel[s] += 1
                x0 = EPS if s < 2 else LX - EPS
                par.append(dict(s=s, x=x0, v=v if s < 2 else -v, ID=ID, M=pend[s]))
                rel.append(dict(step=k, t=t, site=s, ID=ID, M=pend[s], v=v if s < 2 else -v))
                last[s] = t
                pend[s] = 0.0
        for s in range(4):
            pend[s] += PAY[gr][s][0] * A * DT
        keep = []
        for p in par:
            b0 = block_of(p["x"])
            p["x"] += p["v"] * DT
            if p["x"] >= LX or p["x"] <= 0.0:
                ext.append(dict(step=k, ID=p["ID"], M=p["M"]))
                continue
            b1 = block_of(p["x"])
            for n, mp in MAPL.items():
                if mp[b0 - 1] != mp[b1 - 1]:
                    cross[n] += 1
            keep.append(p)
        par = keep
        t += DT
    return rel, ext, cross, par


def dp(fam, ID):
    return 2 * RP[fam] * (-math.log(it.first_uniform(fam, ID))) ** (1.0 / 2.5)


def make(dd, refuse=False, nx=NX, speed=None):
    """The deck in dd/INPUT, input.ini in dd; refuse: block 4 face 2 cell (2, 2) a 400 cell; speed: every site's |v|."""
    shutil.rmtree(dd, ignore_errors=True)
    deck = it.make_deck(os.path.join(dd, "INPUT"), ["--nx", nx, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1, "--blocks",
                                                    4, "--inlet-last", "--families", 2, "--law", 2.5, "RosinRammler"])
    if os.path.lexists(os.path.join(deck, "phase.txt")):
        os.remove(os.path.join(deck, "phase.txt"))
    open(os.path.join(deck, "phase.txt"), "w").write("condensed-dispersed phase\nA 2\n")

    def fn(b, face, m, n, fam, payload):
        key = (b, face, m, n)
        if key not in SITES or (refuse and key == SITES[3]):
            return None
        gp, v = PAY[fam][SITES.index(key)]
        if speed:
            v = speed
        w = payload.split()
        return 402, " ".join(["%.6E" % gp, "%.6E" % v, "0.0", "0.0", "6.0E+02"] + w[5:9])
    it.rewrite_inlets_bf(deck, fn)
    it.write_case(dd, deck, "ta-rank-inj", bc="parcels-per-cell = 3")
    return dd


def launch(drv, n, args, dd, tag, mpiexec, flag):
    """stepdrive args at n ranks (n = 1: no launcher) x 1 thread, RUN_TIMEOUT: (rc, text, root log lines); rc None
    on a timeout."""
    owner = MAPS.get(n)
    cmd = ([drv] if n == 1 else [mpiexec, flag, str(n), drv, "--owner", owner]) + ["--bookabs"] + [str(a) for a in args]
    env = dict(os.environ, OMP_NUM_THREADS="1", KMP_STACKSIZE="100M")
    try:
        p = subprocess.run(cmd, cwd=dd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env,
                           timeout=RUN_TIMEOUT)
        rc, text = p.returncode, p.stdout.decode(errors="replace")
    except subprocess.TimeoutExpired as e:
        rc, text = None, (e.stdout or b"").decode(errors="replace")
    open(os.path.join(dd, tag + ".out"), "w").write(text)
    lg = os.path.join(dd, "OUTPUT", "step-log.txt")
    log = open(lg).read().splitlines() if os.path.isfile(lg) else []
    if n > 1 and ("MPI ranks = %d" % n) not in text:
        rc = "no rank witness"
    return rc, text, log


def run_layout(n, mpiexec, flag, drv, root, fails, nstep=NSTEP, name=None, src=None):
    dd = make(os.path.join(root, name or "n%d" % n))
    args = ["run", 3, repr(DT), nstep, "OUTPUT/popout-%s.bin" % ("end" if src or nstep == NSTEP else "half")]
    if src:
        shutil.copy(src, os.path.join(dd, "popout-half.bin"))
        args.append("popout-half.bin")
    rc, text, log = launch(drv, n, args, dd, "run", mpiexec, flag)
    if rc != 0:
        fails.append("%s: exit %s: %s" % (os.path.basename(dd), rc, block_run.stop_line(text)))
    return dd, rc == 0, text, log


def inj_lines(log):
    return {int(w.split()[1]): " ".join(w.split()[2:]) for w in log if w.startswith("INJ ")}


def check_train(n, dd, log, fails):
    out = os.path.join(dd, "OUTPUT")
    rows = it.rows(os.path.join(out, "injection-A.bin"))
    ext = it.rows(os.path.join(out, "outloc-A.bin"))
    ver, t, mats, win, inj = st.decode_pop(os.path.join(out, "popout-end.bin"), sites=True)
    for gr in (1, 2):
        rel, wext, cross, par = train(gr)
        got = sorted((r for r in rows if r["group"] == gr), key=lambda r: (r["time"], r["ID"]))
        want = sorted(rel, key=lambda r: (r["t"], r["ID"]))
        bad = 0
        if len(got) != len(want):
            fails.append("T1 %d ranks group %d: %d releases, expected %d" % (n, gr, len(got), len(want)))
        for r, w in zip(got, want):
            b, face, m, nn = SITES[w["site"]]
            pt = [EPS if face == 1 else LX - EPS, (m - 0.5) * LY / 2, (nn - 0.5) * LZ / 2]
            if r["ID"] != w["ID"] or it.rel(r["time"], w["t"]) > 1e-12 or \
                    max(abs(a - c) for a, c in zip((r["X"], r["Y"], r["Z"]), pt)) > 1e-12 or \
                    it.rel(r["M"], w["M"]) > 1e-12 or it.rel(r["d_p"], dp(gr, w["ID"])) > 1e-13 or \
                    max(abs(r["U"] - w["v"]), abs(r["V"]), abs(r["W"])) > 1e-11:
                bad += 1
                if bad == 1:
                    fails.append("T1 %d ranks group %d release ID %d: %r, expected %r (d_p %.16e)" %
                                 (n, gr, w["ID"], r, w, dp(gr, w["ID"])))
        ge = sorted((r["ID"], r["M"]) for r in ext if r["group"] == gr)
        we = sorted((w["ID"], w["M"]) for w in wext)
        if [x[0] for x in ge] != [x[0] for x in we] or any(it.rel(a[1], b[1]) > 1e-12 for a, b in zip(ge, we)):
            fails.append("T2 %d ranks group %d: %d exits, expected %d" % (n, gr, len(ge), len(we)))
        last, slots = mats[0][1][gr - 1]
        live = sorted(s["ID"] for s in slots if s["time"] >= 0.0)
        if ver != 4 or inj[0]["bases"][gr - 1] != 0 or last != max(w["ID"] for w in rel) or \
                live != sorted(p["ID"] for p in par):
            fails.append("T4 %d ranks group %d: version %d, base %d, lastID %d (expected %d), %d in flight (expected "
                         "%d)" % (n, gr, ver, inj[0]["bases"][gr - 1], last, max(w["ID"] for w in rel), len(live),
                                  len(par)))
        print("  train %d ranks group %d: %d releases, %d exits, lastID %d, %d in flight; %d release rows off" %
              (n, gr, len(got), len(ge), last, len(live), bad))
    injl = inj_lines(log)
    rate = sum(PAY[gr][s][0] for gr in (1, 2) for s in range(4)) * A
    for k in range(1, NSTEP + 1):
        v = [float(x) for x in injl.get(k, "nan " * 6).split()]
        if it.rel(v[0] + v[5], rate * DT * k) > 1e-12:
            fails.append("T3 %d ranks step %d: released + pending %r, expected %.16e" % (n, k, v[0] + v[5],
                                                                                        rate * DT * k))
            break


def books(n, la, lb, fails):
    sa, sb = [l.split() for l in la if l.startswith("STEP ")], [l.split() for l in lb if l.startswith("STEP ")]
    ka = [l.split() for l in la if l.startswith("BOOKABS ")]
    if len(sa) != len(sb) or len(ka) != len(sa) + 1:
        fails.append("S4 %d ranks: %d and %d STEP lines, %d BOOKABS lines" % (n, len(sa), len(sb), len(ka)))
        return
    worst = 0.0
    for s in range(len(sa)):
        A_ = [float(v) for v in ka[s + 1][3:8]]
        npl = int(ka[s + 1][2])
        for c in range(5):
            bound = 2 * g(npl - 1) * A_[c] / (1 - g(npl - 1))
            d = abs(float(sa[s][4 + c]) - float(sb[s][4 + c]))
            if d > bound:
                fails.append("S4 %d ranks step %d book %d: %.3e > %.3e" % (n, s + 1, c, d, bound))
                return
            worst = max(worst, d / bound if bound > 0 else 0.0)
    print("  books %d ranks: worst |S_n - S_1| / bound %.3f" % (n, worst))


def rank_compare(a, b, want, fails, label):
    p = subprocess.run([sys.executable, "-B", os.path.join(TOOLS, "rank_compare.py"), a, b, "--pop"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    txt = p.stdout.decode()
    print("  %s rank_compare: %s" % (label, " | ".join(l for l in txt.splitlines() if l)[:300]))
    if p.returncode != 0 or "[PASS] %s" % want not in txt:
        fails.append("%s: rank_compare --pop: %s" % (label, [l for l in txt.splitlines() if "FAIL" in l][:3]))
    return txt


def exit_order(d1, dn, n, own, label, fails):
    """S6: dn's exit file (block mode) by (step, group, ID) and equal to d1's (one rank) reordered so, d1's by (step,
    group); returned: the steps whose records lie in blocks of two ranks of own (the block owners), and d1's rows whose
    ID is below the one before it in their step and group."""
    ra = it.rows(os.path.join(d1, "OUTPUT", "outloc-A.bin"))
    rb = it.rows(os.path.join(dn, "OUTPUT", "outloc-A.bin"))
    ka = [(r["time"], r["group"]) for r in ra]
    kb = [(r["time"], r["group"], r["ID"]) for r in rb]
    bad_a = sum(1 for i in range(1, len(ka)) if ka[i] < ka[i - 1])
    bad_b = sum(1 for i in range(1, len(kb)) if kb[i] < kb[i - 1])
    slot = sum(1 for i in range(1, len(ra)) if ka[i] == ka[i - 1] and ra[i]["ID"] < ra[i - 1]["ID"])
    same = sorted(ra, key=lambda r: (r["time"], r["group"], r["ID"])) == rb
    steps = {}
    for r in ra:
        b = min(max(int(r["X"] / (LX / len(own))), 0), len(own) - 1)
        steps.setdefault(r["time"], set()).add(own[b])
    mixed = sum(1 for v in steps.values() if len(v) > 1)
    print("  %s %d ranks exits: %d records in %d steps, %d steps with records of two ranks' blocks; by step, group, ID "
          "%s; the one-rank file reordered so %s; the one-rank file by step and group %s, %d rows below the ID before "
          "them" % (label, n, len(rb), len(steps), mixed, "yes" if not bad_b else "NO (%d rows)" % bad_b,
                    "equal" if same else "DIFFERS", "yes" if not bad_a else "NO (%d rows)" % bad_a, slot))
    if not rb or bad_b or not same or bad_a:
        fails.append("%s %d ranks exits: %d rows out of (step, group, ID), the one-rank file reordered %s, %d one-rank "
                     "rows out of (step, group)" % (label, n, bad_b, "equal" if same else "differs", bad_a))
    return mixed, slot


def leg_train(mpiexec, flag, drv, root, fails):
    tot = {n: 0 for n in MAPL}
    for gr in (1, 2):
        rel, ext, cross, par = train(gr)
        for k in tot:
            tot[k] += cross[k]
    print("  oracle: rank-face crossings at step ends %s" % tot)
    d1, ok1, t1, l1 = run_layout(1, mpiexec, flag, drv, root, fails)
    if ok1:
        check_train(1, d1, l1, fails)
    mixed, slots = 0, 0
    for n in (2, 4):
        dn, okn, tn, ln = run_layout(n, mpiexec, flag, drv, root, fails)
        if not (okn and ok1):
            continue
        check_train(n, dn, ln, fails)
        it.same_bytes(os.path.join(d1, "OUTPUT", "injection-A.bin"), os.path.join(dn, "OUTPUT", "injection-A.bin"),
                      "S1 %d ranks" % n, fails)
        rank_compare(os.path.join(d1, "OUTPUT"), os.path.join(dn, "OUTPUT"), "popout-end.bin", fails,
                     "S2 %d ranks" % n)
        mx, sl = exit_order(d1, dn, n, MAPL[n], "S6", fails)
        mixed += mx
        slots += sl
        if inj_lines(l1) != inj_lines(ln):
            fails.append("S3 %d ranks: the INJ lines differ from the one-rank run's" % n)
        books(n, l1, ln, fails)
        w = [l for l in tn.splitlines() if "block mode: parcels handed over" in l]
        ab = None
        if w:
            x = w[-1].replace("(", " ").replace(")", " ").replace(",", " ").split()
            ab = int(x[x.index("stages") + 1]) + int(x[x.index("events") + 1])
        print("  witness %d ranks: %s; a + b %s >= %d" % (n, w[-1].strip() if w else None, ab, tot[n]))
        if ab is None or ab < tot[n]:
            fails.append("S5 %d ranks: hand-overs %s, crossings %d" % (n, ab, tot[n]))
    if not mixed or not slots:
        fails.append("S6: %d steps whose exit records lie in two ranks' blocks, %d one-rank rows out of ID order "
                     "(both must be above 0)" % (mixed, slots))


def leg_restart(mpiexec, flag, drv, root, fails):
    d1, ok1, t1, l1 = run_layout(1, mpiexec, flag, drv, root, fails)
    dh, okh, th, lh = run_layout(2, mpiexec, flag, drv, root, fails, nstep=200, name="half2")
    if not (ok1 and okh):
        return
    half = os.path.join(dh, "OUTPUT", "popout-half.bin")
    dc, okc, tc, lc = run_layout(4, mpiexec, flag, drv, root, fails, nstep=200, name="cont4", src=half)
    if okc:
        th_ = st.decode_pop(half)[1]
        for f in ("injection-A.bin", "outloc-A.bin"):
            a = [r for r in it.rows(os.path.join(d1, "OUTPUT", f)) if r["time"] >= th_ - 0.5 * DT]
            if f == "outloc-A.bin":
                a = [r for r in it.rows(os.path.join(d1, "OUTPUT", f)) if r["time"] > th_]
            b = it.rows(os.path.join(dc, "OUTPUT", f))
            ka = sorted(a, key=lambda r: (r["group"], r["ID"]))
            kb = sorted(b, key=lambda r: (r["group"], r["ID"]))
            print("  R1 %s: %d rows of the one-rank run after t = %.6e s, %d of the continuation" % (f, len(a), th_,
                                                                                                  len(b)))
            if not a or ka != kb:
                fails.append("R1 %s: the continuation's rows differ from the one-rank run's after the half time" % f)
        cmp1, cmp2 = os.path.join(root, "cmp-one"), os.path.join(root, "cmp-cont")
        for d, src in ((cmp1, d1), (cmp2, dc)):
            os.makedirs(d, exist_ok=True)
            shutil.copy(os.path.join(src, "OUTPUT", "popout-end.bin"), d)
        rank_compare(cmp1, cmp2, "popout-end.bin", fails, "R1")
        i1, ic = inj_lines(l1), inj_lines(lc)
        if any(i1.get(200 + k) != ic.get(k) for k in range(1, 201)):
            fails.append("R1: the continuation's INJ lines are not the one-rank lines of steps 201-400")
    # R2: the deck with three sites per group refuses the one-rank file on every rank
    dr = make(os.path.join(root, "refuse"), refuse=True)
    shutil.copy(os.path.join(d1, "OUTPUT", "popout-end.bin"), dr)
    rc, text, log = launch(drv, 2, ["run", 3, repr(DT), 200, "OUTPUT/popout-cont.bin", "popout-end.bin"], dr, "run",
                           mpiexec, flag)
    print("  R2: exit %s, stop line %s" % (rc, "found" if REFUSE in text else "NOT found"))
    if rc in (0, None, "no rank witness") or REFUSE not in text:
        fails.append("R2: exit %s, %r %s" % (rc, REFUSE, "found" if REFUSE in text else "not found"))
    # R3: one rank's read refused, every rank's verdict the refusal
    src = os.path.join(d1, "OUTPUT", "popout-end.bin")
    raw = open(src, "rb").read()
    g1 = st.decode_pop(src)[2][0][1][0][1]
    cut = g1[len(g1) // 2]["off"] + 10
    for k, path in enumerate(("OUTPUT/no-such.bin", "popout-trunc.bin")):
        dd = make(os.path.join(root, "refuse-one-%d" % (k + 1)))
        shutil.copy(src, dd)
        open(os.path.join(dd, "popout-trunc.bin"), "wb").write(raw[:cut])
        rc, text, log = launch(drv, 2, ["--pop-rank", 1, path, "readstate", "popout-end.bin"], dd, "run", mpiexec,
                               flag)
        rl = {}
        for r in (0, 1):
            p = os.path.join(dd, "OUTPUT", "step-log.rank%d.txt" % r)
            rl[r] = open(p).read().splitlines() if os.path.isfile(p) else []
        why = {r: [l[l.index("|") + 1:l.rindex("|")] for l in rl[r] if l.startswith("READ ")] for r in (0, 1)}
        base = {r: [[int(x) for x in l.split()[1:]] for l in rl[r] if l.startswith("BASE ")] for r in (0, 1)}
        print("  R3 %s: exit %s, rank 0 %r %s, rank 1 %r %s" % (path, rc, why[0], base[0], why[1], base[1]))
        b0 = [x[2] == x[3] for x in base[0]] == [True, True] and [x[3] for x in base[0]] == [315, 261]
        b1 = k == 0 or ([x[2] == x[3] for x in base[1]] == [True, True] and base[1][0][3] == 315)
        if rc != 0 or why[0] != [OTHER] or len(why[1]) != 1 or why[1][0] in ("", OTHER) or not b0 or not b1:
            fails.append("R3 %s: exit %s, reasons %r / %r, bases %r / %r" % (path, rc, why[0], why[1], base[0],
                                                                            base[1]))


def leg_stop(mpiexec, flag, drv, root, fails):
    dh, okh, th, lh = run_layout(2, mpiexec, flag, drv, root, fails, nstep=200, name="half2")
    if not okh:
        return
    half = os.path.join(dh, "OUTPUT", "popout-half.bin")
    raw = bytearray(open(half, "rb").read())
    ver, t, mats, win, inj = st.decode_pop(half, sites=True)
    at = 8 + 4 + 8 + 4 + 4 + 4 + 1 + 4
    if ver != 4 or struct.unpack_from("<q", raw, at)[0] != mats[0][1][0][0]:
        fails.append("stop: popout-half.bin is not a version-4 file with group 1's lastID at byte %d" % at)
        return
    top = 2 ** 63 - 1
    struct.pack_into("<q", raw, at, top - 1)
    struct.pack_into("<q", raw, inj[0]["boffs"][0], top - 1)
    wrap = os.path.join(root, "wrap.bin")
    open(wrap, "wb").write(bytes(raw))
    dd = make(os.path.join(root, "stop"))
    shutil.copy(wrap, os.path.join(dd, "popout-half.bin"))
    rc, text, log = launch(drv, 2, ["run", 3, repr(DT), 200, "OUTPUT/popout-end.bin", "popout-half.bin"], dd, "run",
                           mpiexec, flag)
    print("  stop: exit %s, the ABORT line %s" % (rc, "found" if STOP in text else "NOT found"))
    if rc in (0, None, "no rank witness") or STOP not in text:
        fails.append("stop: exit %s, %r %s" % (rc, STOP, "found" if STOP in text else "not found"))


def leg_face(mpiexec, flag, drv, root, fails):
    """F: --nx 4 (one cell per block along x), every site at 400 m/s: each release enters a cell beside a rank face
    and passes it in its first step (400 m/s x 1e-4 s > dx = 0.0375 m), 20 steps at 1 rank and at 2 (map 1,0,0,1):
    the population and exit records (rank_compare --pop) and the release file byte for byte the 1-rank files; the
    2-rank run's hand-overs at stages and step ends at least the releases (every site's block borders another
    rank's)."""
    ds = {}
    for n in (1, 2):
        dd = make(os.path.join(root, "F%d" % n), nx=4, speed=400.0)
        rc, text, log = launch(drv, n, ["run", 3, repr(DT), 20, "OUTPUT/popout-end.bin"], dd, "run", mpiexec, flag)
        if rc != 0:
            fails.append("F %d rank(s): exit %s: %s" % (n, rc, block_run.stop_line(text)))
            return
        ds[n] = (dd, text)
    it.same_bytes(os.path.join(ds[1][0], "OUTPUT", "injection-A.bin"), os.path.join(ds[2][0], "OUTPUT", "injection-A.bin"),
                  "F releases", fails)
    txt = rank_compare(os.path.join(ds[1][0], "OUTPUT"), os.path.join(ds[2][0], "OUTPUT"), "popout-end.bin", fails,
                       "F")
    exit_order(ds[1][0], ds[2][0], 2, MAPL[2], "F S6", fails)
    nrel = re.search(r"injection-A\.bin: (\d+) keys", txt)
    w = [l for l in ds[2][1].splitlines() if "block mode: parcels handed over" in l]
    ab = None
    if w:
        x = w[-1].replace("(", " ").replace(")", " ").replace(",", " ").split()
        ab = int(x[x.index("stages") + 1]) + int(x[x.index("events") + 1])
    print("  F 2 ranks: %s; releases %s" % (w[-1].strip() if w else "no hand-over line", nrel.group(1) if nrel else None))
    if ab is None or not nrel or ab < int(nrel.group(1)) or int(nrel.group(1)) == 0:
        fails.append("F: hand-overs %s, releases %s" % (ab, nrel.group(1) if nrel else None))


def main():
    mpiexec, flag, drv, what = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3]), sys.argv[4]
    root = os.path.join(HERE, "OUTPUT", what)
    shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root)
    fails = []
    rel1, _, _, _ = train(1)
    rel2, _, _, _ = train(2)
    if (len(rel1), max(r["ID"] for r in rel1), len(rel2), max(r["ID"] for r in rel2)) != (230, 315, 211, 261):
        fails.append("the oracle: %d and %d releases, lastIDs %d and %d (expected 230, 315, 211, 261)" %
                     (len(rel1), len(rel2), max(r["ID"] for r in rel1), max(r["ID"] for r in rel2)))
    {"train": leg_train, "restart": leg_restart, "stop": leg_stop, "face": leg_face}[what](mpiexec, flag, drv, root,
                                                                                         fails)
    it.finish(fails, "ta-rank-inj " + what, {"train": "the release train at 1, 2 and 4 ranks, its closed forms and "
                                                      "the one-rank files",
                                             "restart": "a 2-rank half continued on 4 ranks is the one-rank run; a "
                                                        "refused read stops every rank alike",
                                             "stop": "the 64-bit ID limit stops the job from the owning rank",
                                             "face": "releases that pass a rank face in their first step are the "
                                                     "one-rank run"}[what])


if __name__ == "__main__":
    main()

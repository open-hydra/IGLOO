#!/usr/bin/env python3
"""khrt-deep: breakup children that shed children, down to the fourth generation, whose parcels shed nothing.

    check.py <IGLOO executable> [<ranks> <mpiexec> <its rank flag>]

The deck is built at test time: tools/make_box_case.py --nx 30 --ny 5 --nz 5 --ug 150 --kv 0.05 --rp-sweep (25 inlet
cells: 18 radii from 10 to 30 um that break up, 7 of 0.2 um that do not), water (khrt-e2e's phase and property
files), Reitz-KHRT with B0 = 0.08, B1 = 5, WeLimit = 0.1, mShedLim = 0.3, plane-x = 0.1, time-end = 1e-3 s (the
snapshot), one thread. Serially it runs in OUTPUT/serial/; with <ranks> on one rank and on <ranks> in OUTPUT/mpi/.
  K1  the breakup passes print children at Loop 1 to 4 and none at a fifth
  K2  the exit record by generation: generations 0 to 4 present, none deeper (the fourth sheds nothing)
  K3  every child's ID is childID(25, its parent's ID, its ordinal) (tools/child_ids.check_zones on the trajectory
      zones), children of parents other than 1 present
  K4  each particle file (exits, planes, trajectory zones, snapshot, scatter) holds an ID above 99 999 999 and no ID
      column in asterisks; the release record holds the 25 pinned parcels
  K5  (ranks) the run reports its rank count; every particle file of the N-rank run is the one-rank run's, byte for
      byte, and the coupling source within tools/compare_tec.py's scale-relative tolerance (the sum over ranks is
      re-associated)
  K6  (serial) probe-ids = the ancestors of a generation-3 parcel above 2**31, that parcel, and the range of its
      children's IDs (a token longer than 24 characters): the run integrates those parcels alone, each trajectory zone the
      full run's
  K7  (serial) probe-ids = 0-9223372036854775807 is refused: 'probe-ids: more than 2147483647 IDs'
  K8  (serial) the depth cap where it acts: the same box with B1 = 1, on which a fourth-generation parcel sheds when
      the cap is off, probe-ids = the first-child chain of pinned parcel 4 to generation 4, planes from its birth on
      (K8_PLANES): the deck that ran has B1 = 1 and those planes; passes 1 to 4 print children, no fifth pass does;
      the exit record holds the chain, each parcel inside at time-end (the snapshot, exit code 0); the
      fourth-generation parcel keeps its flow (its mdot the same at every plane it crosses and in its exit record,
      one crossing before its drop lost mShedLim of its birth mass, so before any shed could fire) and its drop mass
      ends below 1 - mShedLim of its birth value (the shed's mass condition met, the shed suppressed)"""
import glob
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import child_ids  # noqa: E402
import datcols  # noqa: E402
from compare_tec import compare_tec, DEFAULT_TOL  # noqa: E402

N0 = 25
T_END = 1.0e-3                  # [IGLOO-Parameters] time-end
MSHED = 0.3                     # [IGLOO-Breakup] mShedLim
K8_PLANES = "8.2e-6 8.5e-6 9e-6 1e-5 1.2e-5 2e-5 1e-4 1e-3 0.01 0.1"   # [m] from the K8 chain's last birth on
RS = ",".join(["%.4g" % (1.0e-5 + 2.0e-5 * k / 17) for k in range(18)] + ["2e-07"] * 7)
INI = """[IGLOO-IO]
gas-file    = INPUT/solfile.tec
print-dcell = 10
out-file    = S
plane-x     = 0.1
[IGLOO-Numerics]
gas-order    = 1
ode-solver   = H-sdirk4
relative-tol = 1e-9
absolute-tol = 1e-9
[IGLOO-Physics]
drag          = Schiller-Naumann
heat-transfer = Ranz-Marshall
breakup       = Reitz-KHRT
[IGLOO-BC]
ds = 10.0
[IGLOO-Breakup]
B0       = 0.08
B1       = 5
WeLimit  = 0.1
mShedLim = 0.3
[IGLOO-Phase]
sigma  = 0.072
mu-liq = 1.0e-3
[GPB-Phase1]
material = A
type     = condensed-dispersed
rho      = 1000
cp       = 4182
[BCB-Block1]
face1 = in
face2 = out
face3 = wall
face4 = wall
face5 = wall
face6 = wall
[out]
type = outlet
[in]
type = inlet
krho = 0.34
dp   = 2e-5
[wall]
type = wall
q    = 0.0
[IGLOO-Parameters]
time-end = 1e-3
"""


def band(n0):
    b = [0]
    for g in range(6):
        b.append(b[-1] + n0 * 1000 ** g)
    return b


B = band(N0)


def gen(i):
    g = 0
    while i > B[g + 1]:
        g += 1
    return g


def ids_of(path):
    """(rows, the ID column's values as ints, its asterisk fields) of a text particle file with an ID column."""
    names, vals, ast, rows = None, [], 0, 0
    for ln in open(path, errors="replace"):
        s = ln.strip()
        if s.lower().startswith("variables"):
            names = [x.strip().strip('"') for x in s.split("=", 1)[1].split(",")]
            continue
        if not s or names is None or s[0].isalpha():
            continue
        t = s.split()
        if len(t) != len(names):
            continue
        rows += 1
        v = t[names.index("ID")]
        if "*" in v:
            ast += 1
        else:
            vals.append(int(v))
    return rows, vals, ast


def by_id(path):
    """The rows of a particle file by ID, their column names without the markup (d<sub>p</sub> -> dp)."""
    out = {}
    for z in datcols.zones(path):
        for r in z["rows"]:
            r = {re.sub(r"<[^>]*>?", "", k): v for k, v in r.items()}
            out.setdefault(r["ID"], []).append(r)
    return out


def deck(dd, probe=None, b1="5", planes=None):
    inp = os.path.join(dd, "INPUT")
    os.makedirs(os.path.join(dd, "OUTPUT"))
    subprocess.check_call([sys.executable, "-B", os.path.join(HERE, "..", "..", "tools", "make_box_case.py"), inp,
                           "--nx", "30", "--ny", "5", "--nz", "5", "--ug", "150", "--kv", "0.05", "--rp-sweep", RS],
                          stdout=subprocess.DEVNULL)
    for f in ("phase.txt", "properties.dat"):
        os.symlink(os.path.relpath(os.path.join(HERE, "..", "khrt-e2e", "INPUT", f), inp), os.path.join(inp, f))
    ini = INI.replace("B1       = 5\n", "B1       = %s\n" % b1)
    if planes:
        ini = ini.replace("plane-x     = 0.1\n", "plane-x     = %s\n" % planes)
    open(os.path.join(dd, "input.ini"), "w").write(ini + ("probe-ids = %s\n" % probe if probe else ""))


def run(dd, cmd, tag, fails):
    with open(os.path.join(dd, "run_out.txt"), "w") as out, open(os.path.join(dd, "run_err.txt"), "w") as err:
        rc = subprocess.call(cmd, cwd=dd, stdout=out, stderr=err, env=dict(os.environ, OMP_NUM_THREADS="1",
                                                                             KMP_STACKSIZE="100M"))
    if rc != 0:
        fails.append("%s: exit %d (%s)" % (tag, rc, open(os.path.join(dd, "run_err.txt")).read()[-300:]))
    return rc == 0


def gates(dd, fails):
    o = os.path.join(dd, "OUTPUT")
    log = open(os.path.join(dd, "run_out.txt")).read().split("\n")
    loops = {}
    for ln in log:
        t = ln.split()
        if t[:1] == ["Loop"] and "children" in ln:
            loops[int(t[1])] = int(t[-1])
    print("  K1 children per pass %r" % loops)
    if sorted(loops) != [1, 2, 3, 4] or min(loops.values()) < 1:
        fails.append("K1: children per pass %r, expected passes 1 to 4 only" % loops)
    _, exits, _ = ids_of(os.path.join(o, "outloc-A.dat"))
    per = {}
    for i in exits:
        per[gen(i)] = per.get(gen(i), 0) + 1
    print("  K2 exits per generation %r" % dict(sorted(per.items())))
    if sorted(per) != [0, 1, 2, 3, 4]:
        fails.append("K2: exits per generation %r, expected generations 0 to 4 and none deeper" % per)
    try:
        zs = datcols.parcel_zones(os.path.join(o, "trajectories-A.dat"))
        bad, late = child_ids.check_zones(zs, N0)
    except (OSError, ValueError) as e:
        fails.append("K3: %s" % e)
        zs, bad, late = [], [], 0
    print("  K3 child IDs: %d children of parents other than 1, %d off the rule" % (late, len(bad)))
    if bad or late == 0:
        fails.append("K3: %d off the rule, e.g. %r; %d children of parents other than 1" % (len(bad), bad[:2], late))
    big = {"trajectories": sum(1 for z in zs if z["id"] > 99999999)}
    for name in ("outloc", "planes", "snapshot", "scatter", "injection"):
        f = os.path.join(o, "%s-A.dat" % name)
        if not os.path.isfile(f):
            big[name] = None
            continue
        rows, vals, ast = ids_of(f)
        big[name] = sum(1 for i in vals if i > 99999999)
        if ast:
            fails.append("K4: %s-A.dat holds %d ID fields in asterisks" % (name, ast))
        if name == "injection" and sorted(vals) != list(range(1, N0 + 1)):
            fails.append("K4: the release record's IDs %r, expected 1-%d" % (sorted(vals)[:5], N0))
    print("  K4 rows with an ID above 99999999 per stream %r, the largest exit ID %d" % (big, max(exits or [0])))
    for name in ("trajectories", "outloc", "planes", "snapshot", "scatter"):
        if not big.get(name):
            fails.append("K4: %s holds no ID above 99999999 (%r)" % (name, big.get(name)))


def probes(one, out, exe, fails):
    """K6 and K7 on the full run's trajectory zones (one)."""
    zs = [z for z in datcols.parcel_zones(os.path.join(one, "OUTPUT", "trajectories-A.dat")) if z["image"] == 0]
    par = {z["id"]: z["parent"] for z in zs}
    kids = {}
    for z in zs:
        kids.setdefault(z["parent"], []).append(z["id"])
    g3 = min((i for i in par if gen(i) == 3 and i > 2 ** 31 and kids.get(i)), default=None)
    if g3 is None:
        fails.append("K6: no generation-3 parcel above 2**31 with children in the full run")
        return
    chain = [g3]
    while chain[-1] > N0:
        chain.append(par[chain[-1]])
    lo, hi = child_ids.child_id(N0, g3, 1), child_ids.child_id(N0, g3, 1000)
    want = sorted(chain + kids[g3])
    tok = " ".join(str(i) for i in reversed(chain)) + " %d-%d" % (lo, hi)
    dd = os.path.join(out, "probe")
    deck(dd, tok)
    if run(dd, [exe], "K6 probe", fails):
        pz = [z for z in datcols.parcel_zones(os.path.join(dd, "OUTPUT", "trajectories-A.dat")) if z["image"] == 0]
        full = {z["id"]: z["rows"] for z in zs}
        got = sorted(z["id"] for z in pz)
        same = all(z["rows"] == full.get(z["id"]) for z in pz)
        print("  K6 probe-ids = %s: %d parcels integrated, %s, each zone the full run's: %s" %
              (tok, len(got), got if len(got) < 9 else got[:4] + ["..."], same))
        if got != want or not same:
            fails.append("K6: probe-ids %r integrated %r, expected %r; zones equal %s" % (tok, got, want, same))
    dd = os.path.join(out, "probe-long")
    deck(dd, "0-9223372036854775807")
    with open(os.path.join(dd, "run_out.txt"), "w") as o, open(os.path.join(dd, "run_err.txt"), "w") as e:
        rc = subprocess.call([exe], cwd=dd, stdout=o, stderr=e, env=dict(os.environ, OMP_NUM_THREADS="1"))
    text = open(os.path.join(dd, "run_out.txt")).read() + open(os.path.join(dd, "run_err.txt")).read()
    msg = "probe-ids: more than 2147483647 IDs"
    print("  K7 probe-ids = 0-9223372036854775807: exit %d, %r %s" % (rc, msg, "found" if msg in text else "NOT found"))
    if rc == 0 or msg not in text:
        fails.append("K7: exit %d, %r %s" % (rc, msg, "found" if msg in text else "NOT found"))


def capleg(out, exe, fails):
    """K8: the first-child chain of pinned parcel 4 down to generation 4 on the B1 = 1 deck."""
    chain = [4]
    for g in range(4):
        chain.append(child_ids.child_id(N0, chain[-1], 1))
    dd = os.path.join(out, "cap")
    deck(dd, " ".join(str(i) for i in chain), b1="1", planes=K8_PLANES)
    ini = open(os.path.join(dd, "input.ini")).read()
    b1 = re.findall(r"^B1\s*=\s*(\S+)", ini, re.M)
    pls = [p.strip() for p in re.findall(r"^plane-x\s*=(.*)$", ini, re.M)]
    if b1 != ["1"] or pls != [K8_PLANES]:
        fails.append("K8: the deck that ran has B1 = %r and plane-x = %r, expected 1 and %r" % (b1, pls, K8_PLANES))
        return
    if not run(dd, [exe], "K8 cap", fails):
        return
    loops = {}
    for ln in open(os.path.join(dd, "run_out.txt")):
        t = ln.split()
        if t[:1] == ["Loop"] and "children" in ln:
            loops[int(t[1])] = int(t[-1])
    rows, exits, _ = ids_of(os.path.join(dd, "OUTPUT", "outloc-A.dat"))
    print("  K8 B1 = 1, probe-ids = %s: children per pass %r, exits %r" % (" ".join(map(str, chain)), loops, exits))
    if sorted(loops) != [1, 2, 3, 4] or min(loops.values()) < 1:
        fails.append("K8: children per pass %r, expected passes 1 to 4 and no fifth (a fourth-generation parcel sheds "
                     "nothing)" % loops)
    if sorted(exits) != chain:
        fails.append("K8: the exit record holds %r, expected the chain %r" % (sorted(exits), chain))
    o = os.path.join(dd, "OUTPUT")
    try:
        ex, sn, cr = (by_id(os.path.join(o, "%s-A.dat" % n)) for n in ("outloc", "snapshot", "planes"))
        tr = {z["id"]: [{re.sub(r"<[^>]*>?", "", k): v for k, v in r.items()} for r in z["rows"]]
              for z in datcols.parcel_zones(os.path.join(o, "trajectories-A.dat")) if z["image"] == 0}
    except (OSError, ValueError) as e:
        fails.append("K8: %s" % e)
        return
    inside = [i for i in chain if len(sn.get(i, [])) == 1 and sn[i][0]["time"] == T_END and
              [r["bc"] for r in ex.get(i, [])] == [0]]
    print("  K8 inside at time-end (snapshot, exit code 0): %r" % inside)
    if inside != chain:
        fails.append("K8: inside at time-end %r, expected the chain %r" % (inside, chain))
    g4 = chain[-1]
    if not tr.get(g4) or not cr.get(g4) or not sn.get(g4) or not ex.get(g4):
        fails.append("K8: the fourth-generation parcel %d has no trajectory, plane, snapshot or exit row" % g4)
        return
    mb, ms, mx = tr[g4][0]["mp"], sn[g4][0]["mp"], ex[g4][0]["mdot"]
    md = [r["mdot"] for r in cr[g4]]
    pre = [r["X"] for r in cr[g4] if r["mp"] >= (1.0 - MSHED) * mb]
    print("  K8 parcel %d: birth drop mass %.6e, %d plane crossings (%d before mShedLim), mdot %.8e to %.8e, exit "
          "mdot %.6e; drop mass at time-end %.6e = %.4f of its birth value" %
          (g4, mb, len(md), len(pre), min(md), max(md), mx, ms, ms / mb))
    # one double printed with 9 digits (ES16.8E2, planes: 5e-9 relative) and with 6 (E13.6E2, exit: 5e-6 relative)
    if not pre or max(md) - min(md) > 1.0e-8 * max(md) or abs(mx - md[0]) > (5.0e-6 + 5.0e-9) * md[0]:
        fails.append("K8: the fourth-generation parcel's flow moved: plane mdot %.8e to %.8e, exit %.6e, %d crossings "
                     "before mShedLim" % (min(md), max(md), mx, len(pre)))
    if not ms < (1.0 - MSHED) * mb:
        fails.append("K8: the fourth-generation parcel's drop mass at time-end %.6e, not below %.1f of its birth value "
                     "%.6e (nothing for the cap to stop)" % (ms, 1.0 - MSHED, mb))


def main():
    exe = os.path.abspath(sys.argv[1])
    ranks = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    out = os.path.join(HERE, "OUTPUT", "mpi" if ranks else "serial")
    shutil.rmtree(out, ignore_errors=True)
    fails = []
    one = os.path.join(out, "run")
    deck(one)
    cmd1 = [exe] if not ranks else [sys.argv[3], sys.argv[4], "1", exe]
    if run(one, cmd1, "run", fails):
        gates(one, fails)
        if not ranks:
            probes(one, out, exe, fails)
            capleg(out, exe, fails)
    if ranks and not fails:
        many = os.path.join(out, "run%d" % ranks)
        deck(many)
        if run(many, [sys.argv[3], sys.argv[4], str(ranks), exe], "run%d" % ranks, fails):
            if "MPI ranks = %d" % ranks not in open(os.path.join(many, "run_out.txt")).read():
                fails.append("K5: the run does not report %d ranks (an MPI build?)" % ranks)
            a = sorted(os.path.basename(f) for f in glob.glob(os.path.join(one, "OUTPUT", "*")))
            b = sorted(os.path.basename(f) for f in glob.glob(os.path.join(many, "OUTPUT", "*")))
            dat = [f for f in a if not f.endswith(".tec")]
            diff = [f for f in dat if f not in b or open(os.path.join(one, "OUTPUT", f), "rb").read() !=
                    open(os.path.join(many, "OUTPUT", f), "rb").read()]
            tec = [(f,) + compare_tec(os.path.join(one, "OUTPUT", f), os.path.join(many, "OUTPUT", f))
                   for f in a if f.endswith(".tec") and f in b]
            print("  K5 %d ranks: %d particle files, %d differ from the one-rank run's; %s" %
                  (ranks, len(dat), len(diff), ", ".join("%s %d of %d values differ, worst %.1e of its scale" %
                                                         (f, nd, nv, w) for f, ok, w, nd, nv in tec)))
            if diff or a != b or not tec:
                fails.append("K5: %d ranks against one: files %r differ" %
                             (ranks, (diff or sorted(set(a) ^ set(b)) or ["no .tec field"])[:4]))
            for f, ok, w, nd, nv in tec:
                if not ok:
                    fails.append("K5: %s on %d ranks %.1e of its scale from the one-rank run's (tolerance %.0e)" %
                                 (f, ranks, w, DEFAULT_TOL))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    tail = ", the same files on %d ranks" % ranks if ranks else "; probe-ids of 64-bit IDs"
    print("[PASS] khrt-deep: children of children to the fourth generation, which sheds nothing; every child's ID by "
          "the rule; IDs above 99999999 in full in every particle file" + tail)


main()

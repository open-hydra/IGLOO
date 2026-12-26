"""Helpers of the time-accurate injection cases (tests/coupling/step-inj-*/check.py): the box deck of
tools/make_box_case.py with its inlet records rewritten, a leg's input.ini and its stepdrive run, the setup notice,
the SITE, POINT, INJ and STEP lines of the step log, the release and exit records (binary, scripts/igloo_particles.py)
and the closed forms of a site on the box (bc_center points, a straight line at the release velocity)."""
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "scripts"))
import igloo_particles as ipf  # noqa: E402
import step_tools as st  # noqa: E402

LX, LY, LZ = 0.15, 0.05, 0.05      # make_box_case.py's box
RHO_G, MU_G, UG = 1.2, 1.8e-5, 10.0  # its gas
RHO_P, D_P = 2950.0, 2 * 5.945e-6  # input.ini's rho, the deck's Dirac radius 5.945e-6 m
EPS_PIN = 1.0e-8                    # pin_particles_bc_center: the point eps inside the inlet face, along the normal
KRHO1 = 0.34 / (1.0 - 0.34)         # field 1 of its 401 records after tools/bc401.py (one family, G = 0)
NOTICE = re.compile(r" IGLOO: time-accurate injection: (\d+) sites, (\d+) points, parcels-per-cell = (\d+)")
STOP_RC = int(os.environ.get("IGLOO_ERROR_STOP_RC", "128"))

INI = """; time-accurate injection on the box of tools/make_box_case.py: {what}
[IGLOO-IO]
gas-file        = INPUT/solfile.tec
out-file        = S
particle-format = {fmt}
{io}
{pop}[IGLOO-Numerics]
gas-order      = {order}
time-accurate  = {ta}
step-tolerance = 1e-3

[IGLOO-Physics]
drag          = {drag}
heat-transfer = {heat}

[IGLOO-BC]
{bc}
{extra}
[GPB-Phase1]
type = condensed-dispersed
rho  = 2950
cp   = 1250
"""


def make_deck(path, args):
    """tools/make_box_case.py <path> <args> (its stdout dropped); the common phase and properties files linked unless
    the generator wrote its own phase file."""
    os.makedirs(path, exist_ok=True)
    subprocess.run([sys.executable, os.path.join(HERE, "make_box_case.py"), path] + [str(a) for a in args],
                   check=True, stdout=subprocess.DEVNULL)
    for f in ("phase.txt", "properties.dat"):
        if not os.path.lexists(os.path.join(path, f)):
            os.symlink(os.path.join(HERE, "..", "common", f), os.path.join(path, f))
    return path


def rewrite_inlets(path, fn):
    """Each inlet record of path/bc.txt (header `b face m n 1 401`, then its payload line) through fn(m, n, payload):
    None (the cell becomes a 400 cell, header only) or (code, payload)."""
    lines = open(os.path.join(path, "bc.txt")).read().split("\n")
    out, i = [], 0
    while i < len(lines):
        w = lines[i].split()
        if len(w) == 6 and w[5] == "401":
            r = fn(int(w[2]), int(w[3]), lines[i + 1])
            if r is None:
                out.append(lines[i][:-3] + "400")
            else:
                out.append(lines[i][:-3] + "%3d" % r[0])
                out.append(r[1])
            i += 2
            continue
        out.append(lines[i])
        i += 1
    open(os.path.join(path, "bc.txt"), "w").write("\n".join(out))


def rewrite_inlets_bf(path, fn):
    """As rewrite_inlets, with fn(b, face, m, n, fam, payload): fam the record's family, the k-th record of one
    (b, face, m, n) in the file (the generator writes the family copies inside the block loop)."""
    lines = open(os.path.join(path, "bc.txt")).read().split("\n")
    out, seen, i = [], {}, 0
    while i < len(lines):
        w = lines[i].split()
        if len(w) == 6 and w[5] == "401":
            key = tuple(int(x) for x in w[:4])
            seen[key] = seen.get(key, 0) + 1
            r = fn(key[0], key[1], key[2], key[3], seen[key], lines[i + 1])
            if r is None:
                out.append(lines[i][:-3] + "400")
            else:
                out.append(lines[i][:-3] + "%3d" % r[0])
                out.append(r[1])
            i += 2
            continue
        out.append(lines[i])
        i += 1
    open(os.path.join(path, "bc.txt"), "w").write("\n".join(out))


def write_case(dd, deck, what, drag="NoDrag", heat="NoHeat", order=1, fmt="binary", bc="parcels-per-cell = 3",
               pop="", ta="true", extra="", io=""):
    """dd/input.ini (INI above; io: more [IGLOO-IO] lines; pop: the [IGLOO-Parameters] keys, the section written only
    with keys), dd/INPUT -> deck, dd/OUTPUT/; returns dd."""
    os.makedirs(os.path.join(dd, "OUTPUT"), exist_ok=True)
    block = "[IGLOO-Parameters]\n%s\n\n" % pop if pop else ""
    open(os.path.join(dd, "input.ini"), "w").write(INI.format(what=what, fmt=fmt, pop=block, order=order, ta=ta,
                                                              drag=drag, heat=heat, bc=bc, extra=extra, io=io))
    if not os.path.lexists(os.path.join(dd, "INPUT")):
        os.symlink(os.path.abspath(deck), os.path.join(dd, "INPUT"))
    return dd


def leg(drv, dd, args, tag, threads=None, expect_rc=0, fails=None):
    """stepdrive <args> in the leg directory dd (tools/step_tools.run there): (rc, stdout, stderr, step log)."""
    here = os.getcwd()
    os.chdir(dd)
    try:
        return st.run(drv, args, tag, threads=threads, expect_rc=expect_rc, fails=fails)
    finally:
        os.chdir(here)


def notice(out):
    """(sites, points, N) of the setup notice in a run's stdout, None without one."""
    m = NOTICE.search(out)
    return None if m is None else tuple(int(x) for x in m.groups())


def parse(log):
    """SITE, POINT, INJ and STEP lines of a step log: {"SITE": [dict], "POINT": {(m, g, s): [xyz, ...]},
    "INJ": {step: [mass, px, py, pz, energy, pending]}, "STEP": {step: [t, offer, mass, px, py, pz, energy]}}."""
    d = {"SITE": [], "POINT": {}, "INJ": {}, "STEP": {}}
    for ln in log:
        w = ln.split()
        if not w:
            continue
        if w[0] == "SITE" and len(w) == 17:
            v = [int(x) for x in w[1:14]]
            d["SITE"].append(dict(m=v[0], g=v[1], s=v[2], key=v[3:7], cell=v[7:11], code=v[11], P=v[12],
                                  pending=float(w[14]), tLast=float(w[15]), nReleased=int(w[16])))
        elif w[0] == "POINT" and len(w) == 8:
            d["POINT"].setdefault((int(w[1]), int(w[2]), int(w[3])), []).append([float(x) for x in w[5:8]])
        elif w[0] == "INJ" and len(w) == 8:
            d["INJ"][int(w[1])] = [float(x) for x in w[2:8]]
        elif w[0] == "STEP" and len(w) == 9:
            d["STEP"][int(w[1])] = [float(x) for x in w[2:9]]
    return d


def injm(log):
    """stepdrive's INJM lines: {(step, material): [mass, px, py, pz, energy, pending]}."""
    return {(int(w[1]), int(w[2])): [float(x) for x in w[3:9]] for w in (ln.split() for ln in log)
            if len(w) == 9 and w[0] == "INJM"}


def two_material_deck(path, args):
    """tools/make_box_case.py <args> --families 2 read as two materials of one group each: A = family 1 (the common
    table), B = family 2 (its records' field 1 and radius the generator's, the Rosin-Rammler law of n = 2.5, density
    1000 in its own zone of properties.dat). Returns the deck and field 1 of A and of B."""
    deck = make_deck(path, list(args) + ["--families", 2])
    open(os.path.join(deck, "phase.txt"), "w").write("condensed-dispersed phase\nA 1\nB 1\n")
    prop = os.path.join(deck, "properties.dat")
    common = [ln for ln in open(os.path.realpath(prop)).read().split("\n") if ln.strip()]
    os.remove(prop)
    zone_b = [common[2].replace('"A"', '"B"'), common[3]]
    zone_b += [" ".join(w[:2] + ["1000.000000"] + w[3:]) for w in (ln.split() for ln in common[4:])]
    open(prop, "w").write("\n".join(common + zone_b) + "\n")
    lines = open(os.path.join(deck, "bc.txt")).read().split("\n")
    nin = sum(1 for ln in lines if len(ln.split()) == 6 and ln.split()[5] == "401") // 2
    k = [0]

    def fn(m, n, payload):
        k[0] += 1
        w = payload.split()
        if k[0] > nin:
            w[6], w[7] = "2.5", "RosinRammler"
        return 401, " ".join(w)
    rewrite_inlets(deck, fn)
    lines = open(os.path.join(deck, "bc.txt")).read().split("\n")
    field1 = [float(lines[i + 1].split()[0]) for i, ln in enumerate(lines)
              if len(ln.split()) == 6 and ln.split()[5] == "401"]
    return deck, [field1[0], field1[nin]]


GPB2 = "[GPB-Phase2]\ntype = condensed-dispersed\nrho  = 1000\ncp   = 1250\n"


def same_bytes(pa, pb, what, fails):
    """pa and pb byte for byte; a missing file is a failure (fails), never an exception. Returns the two sizes."""
    if not (os.path.isfile(pa) and os.path.isfile(pb)):
        fails.append("%s: %s not written (%s, %s)" % (what, os.path.basename(pb), os.path.isfile(pa),
                                                      os.path.isfile(pb)))
        return None
    x, y = open(pa, "rb").read(), open(pb, "rb").read()
    if x != y:
        fails.append("%s: %s and %s differ" % (what, pa, pb))
    return len(x), len(y), x == y


def rows(path):
    """The rows of a binary particle file as dicts, in file order ([] when the file is absent)."""
    if not os.path.isfile(path):
        return []
    head, r = ipf.read(path)
    return [{n: r[n][k].item() for n in r.dtype.names} for k in range(len(r))]


def rate_401(ny, nz, krho=KRHO1, rho=RHO_G, u=UG, G=0.0):
    """A 401 site's mass flow [kg/s] on the box: krho (|mdotGas| + G area), mdotGas = rho u area."""
    return krho * (rho * u * (LY / ny) * (LZ / nz) + G * (LY / ny) * (LZ / nz))


def point(m, n, ny, nz):
    """The bc_center point of face-1 cell (m, n): eps inside the face centre."""
    return [EPS_PIN, (m - 0.5) * LY / ny, (n - 0.5) * LZ / nz]


def site_order(ny, nz, keep=None):
    """Face-1 cells (m, n) in pinning order (m outer, n inner), those keep(m, n) accepts."""
    return [(m, n) for m in range(1, ny + 1) for n in range(1, nz + 1) if keep is None or keep(m, n)]


def parcel_mass(d=D_P, rho=RHO_P):
    return 3.141592653589793 / 6.0 * rho * d ** 3


def release_train(nx, sites, N, dts, rate, v=UG, t0=0.0, fixed_in_cell=0, fac=None, lx=LX, base=None):
    """The release rule of a ballistic box (every parcel at its release speed along x from x = EPS_PIN), stepped as
    stepdrive steps it, independent of IGLOO: per step the test on the state at its start (pending > 0, own-born count
    <= N, clock - last >= tau_res / (N + 1) (1 - 1e-12), tau_res = (dx - EPS_PIN) / v), the release of the whole
    pending mass, then pending += rate dt. rate and v: one value, or one per site. fac(k): the factor of step k on
    the rate and the speed handed before its offer (stepdrive vary), 1 without. fixed_in_cell: parcels of a
    population file in each injection cell, never counted. IDs by the cell rule: the k-th release (k from 0) of the
    site of index s (1-based, pinning order) is base + s + S k, S = len(sites); base = the group's largest ID before
    its sites' first release (None: fixed_in_cell). Returns the releases [dict(step, t, site, ID, M, v)] and the
    exits [dict(step, ID, M)]; lx the deck's length along x."""
    dx = lx / nx
    rates = list(rate) if isinstance(rate, (list, tuple)) else [rate] * len(sites)
    vs = list(v) if isinstance(v, (list, tuple)) else [v] * len(sites)
    base = fixed_in_cell if base is None else base
    pend, last, nrel, par, t = [0.0] * len(sites), [t0] * len(sites), [0] * len(sites), [], t0
    rel, ext = [], []
    for k, dt in enumerate(dts, 1):
        f = 1.0 if fac is None else fac(k)
        own = [0] * len(sites)
        for p in par:
            if p["x"] < dx:
                own[p["s"]] += 1
        for s in range(len(sites)):
            vk = vs[s] if fac is None else vs[s] * f
            tres = (dx - EPS_PIN) / vk
            if pend[s] > 0.0 and own[s] <= N and t - last[s] >= tres / (N + 1) * (1.0 - 1e-12):
                ID = base + (s + 1) + len(sites) * nrel[s]
                nrel[s] += 1
                par.append(dict(s=s, x=EPS_PIN, ID=ID, M=pend[s], v=vk))
                rel.append(dict(step=k, t=t, site=s, ID=ID, M=pend[s], v=vk))
                last[s] = t
                pend[s] = 0.0
        for s in range(len(sites)):
            pend[s] += (rates[s] if fac is None else rates[s] * f) * dt
        keep = []
        for p in par:
            p["x"] += p["v"] * dt
            if p["x"] >= lx:
                ext.append(dict(step=k, ID=p["ID"], M=p["M"]))
            else:
                keep.append(p)
        par = keep
        t += dt
    return rel, ext


def to402(m, n, p):
    """rewrite_inlets' fn of the own-born decks: face-1 cell (1, 1) a 402 (gp 0.5 kg/s/m^2, |v| 10 m/s along the
    inward normal, Tp 600 K, the record's radius, law and ds), the other inlet cells 400."""
    if (m, n) != (1, 1):
        return None
    w = p.split()
    return 402, " ".join(["5.0E-01", "1.0E+01", "0.0", "0.0", "6.0E+02"] + w[5:9])


def k_stokes(delta, d=D_P, u=UG, rho=RHO_P, mu=MU_G):
    """The Stokes speed ratio K a particle released at rest reaches over delta in the gas at speed u: -ln(1 - K) - K =
    delta / (u tau), tau = rho d^2 / (18 mu), by bisection (200 halvings), independent of the solver's march."""
    rhs = delta / (u * rho * d ** 2 / (18.0 * mu))
    lo, hi = 0.0, 1.0 - 1e-16
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if -math.log(1.0 - mid) - mid < rhs:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


_M64 = (1 << 64) - 1
_GOLDEN, _IDMIX = 0x9E3779B97F4A7C15, 0xC2B2AE3D27D4EB4F
_MIXA, _MIXB = 0xBF58476D1CE4E5B9, 0x94D049BB133111EB


def _mix64(z):
    z = ((z ^ (z >> 30)) * _MIXA) & _M64
    z = ((z ^ (z >> 27)) * _MIXB) & _M64
    return z ^ (z >> 31)


def first_uniform(fam, ID, seed=42):
    """The first uniform of a parcel's stream, as src/lib/Lib_Statistics.f90 draws it: splitmix64 seeded by rngSeedFor
    (seed + fam GOLDEN + ID IDMIX, mixed), then rngNext (the Weyl step, the top 53 bits of the mix; 0 skipped)."""
    s = _mix64((((seed + fam * _GOLDEN) & _M64) + ID * _IDMIX) & _M64)
    while True:
        s = (s + _GOLDEN) & _M64
        u = (_mix64(s) >> 11) * (1.0 / 9007199254740992.0)
        if u > 0.0:
            return u


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def finish(fails, name, text):
    """The case's verdict: every failure, exit 1; else the PASS line."""
    if fails:
        for f in fails:
            print("[FAIL] " + f)
        sys.exit(1)
    print("[PASS] %s: %s" % (name, text))

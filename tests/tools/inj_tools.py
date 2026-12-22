"""Helpers of the time-accurate injection cases (tests/coupling/step-inj-*/check.py): the box deck of
tools/make_box_case.py with its inlet records rewritten, a leg's input.ini and its stepdrive run, the setup notice,
the SITE, POINT, INJ and STEP lines of the step log, the release and exit records (binary, scripts/igloo_particles.py)
and the closed forms of a site on the box (bc_center points, a straight line at the release velocity)."""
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


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def finish(fails, name, text):
    """The case's verdict: every failure, exit 1; else the PASS line."""
    if fails:
        for f in fails:
            print("[FAIL] " + f)
        sys.exit(1)
    print("[PASS] %s: %s" % (name, text))

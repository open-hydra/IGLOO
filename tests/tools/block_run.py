#!/usr/bin/env python3
"""Shared steps of the block-mode gates (tests/mpi/block-*): a deck built at test time from tools/make_box_case.py
or copied from a stored case, a run under mpiexec at n ranks x 1 thread, the rank witness, and file comparisons."""
import math
import os
import shutil
import signal
import subprocess
import sys

TOOLS = os.path.dirname(os.path.abspath(__file__))
TESTS = os.path.dirname(TOOLS)


def box_deck(dd, args, ini, extra=""):
    """A make_box_case.py deck in dd (INPUT/ and OUTPUT/), its input.ini the text ini plus extra."""
    shutil.rmtree(dd, ignore_errors=True)
    os.makedirs(os.path.join(dd, "OUTPUT"))
    subprocess.check_call([sys.executable, "-B", os.path.join(TOOLS, "make_box_case.py"), os.path.join(dd, "INPUT")]
                          + list(args), stdout=subprocess.DEVNULL)
    shutil.copy(os.path.join(TESTS, "standard", "drag-stokes", "INPUT", "phase.txt"), os.path.join(dd, "INPUT"))
    shutil.copy(os.path.join(TESTS, "standard", "drag-stokes", "INPUT", "properties.dat"), os.path.join(dd, "INPUT"))
    open(os.path.join(dd, "input.ini"), "w").write(ini + extra)


SPLIT = [((0, 0, 0), (4, 8, 4)), ((4, 0, 0), (8, 3, 4)), ((4, 3, 0), (8, 8, 4))]   # node boxes, cells of 0.01 m


def split_face_deck(dd, ini):
    """Three blocks of 0.01 m cells (SPLIT): block 1 (4 x 8 x 4) has blocks 2 (4 x 3 x 4, rows 1-3) and 3 (4 x 5 x 4,
    rows 4-8) behind its face 2; blocks 2 and 3 meet at y = 0.03 (face 4 / face 3). Every face joint a 101 face, the
    others 400; make_box_case.py's uniform gas; INPUT/ and OUTPUT/ in dd, input.ini the text ini."""
    sys.path.insert(0, TOOLS)
    import make_box_case as mbc
    shutil.rmtree(dd, ignore_errors=True)
    os.makedirs(os.path.join(dd, "OUTPUT"))
    os.makedirs(os.path.join(dd, "INPUT"))
    h = 0.01
    with open(os.path.join(dd, "INPUT", "solfile.tec"), "w") as f:
        f.write(' TITLE="IGLOO verification: three blocks, one face split between two"\n')
        f.write(mbc.VARLINE)
        for b, (lo, hi) in enumerate(SPLIT):
            I, J, K = (hi[a] - lo[a] + 1 for a in range(3))
            f.write(f' Zone T="block: {b + 1}",I={I},J={J},K={K}\n')
            f.write(f' ,DATAPACKING=BLOCK,  VARLOCATION=([4-{3 + len(mbc.GAS_VARS)}]=CELLCENTERED)\n')
            for a in range(3):
                for k in range(K):
                    for j in range(J):
                        for i in range(I):
                            f.write(f"  {h * ((i, j, k)[a] + lo[a]):.15E}\n")
            for name, val in mbc.GAS_VARS:
                f.writelines([f"  {val:.15E}\n"] * ((I - 1) * (J - 1) * (K - 1)))
    conn = {}
    for j in range(1, 9):
        for k in range(1, 5):
            conn[(1, 2, j, k)] = (2, 1, j, k, 1) if j <= 3 else (3, 1, j - 3, k, 1)
            if j <= 3:
                conn[(2, 1, j, k)] = (1, 4, j, k, 2)
            else:
                conn[(3, 1, j - 3, k)] = (1, 4, j, k, 2)
    for i in range(1, 5):
        for k in range(1, 5):
            conn[(2, 4, i, k)] = (3, i, 1, k, 3)
            conn[(3, 3, i, k)] = (2, i, 3, k, 4)
    with open(os.path.join(dd, "INPUT", "bc.txt"), "w") as f:
        for b, (lo, hi) in enumerate(SPLIT, 1):
            nc = [hi[a] - lo[a] for a in range(3)]
            ranges = {1: (nc[1], nc[2]), 2: (nc[1], nc[2]), 3: (nc[0], nc[2]), 4: (nc[0], nc[2]), 5: (nc[0], nc[1]),
                      6: (nc[0], nc[1])}
            for face in range(1, 7):
                for n in range(1, ranges[face][1] + 1):
                    for m in range(1, ranges[face][0] + 1):
                        c = conn.get((b, face, m, n))
                        f.write(f"   {b:6d}{face:6d}{m:6d}{n:6d}{1:6d}{101 if c else 400:6d}\n")
                        if c:
                            f.write("".join(f"{x:6d}" for x in c).rjust(33) + f"{1:6d}{0:6d}{0:6d}{1:6d}\n")
    for fn in ("phase.txt", "properties.dat"):
        shutil.copy(os.path.join(TESTS, "standard", "drag-stokes", "INPUT", fn), os.path.join(dd, "INPUT"))
    open(os.path.join(dd, "input.ini"), "w").write(ini)


TEE = [((0, 0, 0), (4, 8, 4)), ((4, 0, 0), (8, 3, 4)), ((4, 3, 0), (8, 8, 4))]
TEE1 = [((0, 0, 0), (4, 8, 1)), ((4, 0, 0), (8, 3, 1)), ((4, 3, 0), (8, 8, 1))]   # one layer: planar
CORNER = [((0, 0, 0), (4, 4, 3)), ((4, 0, 0), (8, 4, 3)), ((0, 4, 0), (4, 8, 3)), ((4, 4, 0), (8, 8, 3))]


def lattice_node(I, J, K, wave, kz=0.4):
    """The node (I, J, K) of the global lattice of 0.01 m cells; wave: x moved by wave h sin(0.6 J + kz K) and y by
    wave h sin(0.7 I), so the planes x = const and y = const are curved and blocks on one lattice stay conformal."""
    h = 0.01
    return (h * (I + wave * math.sin(0.6 * J + kz * K)), h * (J + wave * math.sin(0.7 * I)), h * K)


def lattice_gas(c):
    """A gas that differs in every cell, every value positive, from the cell centre c (rho, U, V, W, P, T, MIL, KL,
    GAM, R, MIT and the zero particle variables, in make_box_case's VARIABLES order)."""
    x, y, z = c
    s = math.sin(37.0 * x + 23.0 * y + 11.0 * z)
    t = math.cos(29.0 * x - 31.0 * y + 17.0 * z)
    return [1.2 * (1 + 0.1 * s), 10.0 + 3.0 * t, 1.5 * s, 0.5 * t, 101325.0, 600.0 + 1000.0 * x + 2000.0 * y * y + 50 * t,
            1.8e-5 * (1 + 0.1 * t), 0.026 * (1 + 0.1 * s), 1.4 + 0.01 * t, 287.0 + 5.0 * s, 1.8e-5 * (1 + 0.1 * t),
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]


def lattice_deck(dd, ini, boxes, wave=0.0, inlet=False, codes=None):
    """Blocks on one lattice of 0.01 m cells, boxes [(lo, hi)] of node indices (lattice_node, curved by wave; one
    layer of cells: planar, its nodes' x independent of z): every face cell whose neighbour across the face lies in
    another block's first layer a 101 face cell, face 1 at the lattice's lowest x a 401 inlet (inlet) or 400, codes
    {(block, face): code} on the other outer faces, else 400; lattice_gas at the cell centres; INPUT/ and OUTPUT/ in
    dd, input.ini the text ini."""
    sys.path.insert(0, TOOLS)
    import make_box_case as mbc
    import bc401
    shutil.rmtree(dd, ignore_errors=True)
    os.makedirs(os.path.join(dd, "OUTPUT"))
    os.makedirs(os.path.join(dd, "INPUT"))
    kz = 0.0 if all(hi[2] - lo[2] == 1 for lo, hi in boxes) else 0.4
    codes = codes or {}
    with open(os.path.join(dd, "INPUT", "solfile.tec"), "w") as f:
        f.write(' TITLE="IGLOO verification: blocks on one lattice"\n')
        f.write(mbc.VARLINE)
        for b, (lo, hi) in enumerate(boxes):
            I, J, K = (hi[a] - lo[a] + 1 for a in range(3))
            f.write(f' Zone T="block: {b + 1}",I={I},J={J},K={K}\n')
            f.write(f' ,DATAPACKING=BLOCK,  VARLOCATION=([4-{3 + len(mbc.GAS_VARS)}]=CELLCENTERED)\n')
            for a in range(3):
                for k in range(K):
                    for j in range(J):
                        for i in range(I):
                            f.write(f"  {lattice_node(i + lo[0], j + lo[1], k + lo[2], wave, kz)[a]:.15E}\n")
            gas = []
            for k in range(K - 1):
                for j in range(J - 1):
                    for i in range(I - 1):
                        nodes = [lattice_node(i + lo[0] + di, j + lo[1] + dj, k + lo[2] + dk, wave, kz)
                                 for di in (0, 1) for dj in (0, 1) for dk in (0, 1)]
                        gas.append(lattice_gas([sum(p[a] for p in nodes) / 8.0 for a in range(3)]))
            for v in range(len(mbc.GAS_VARS)):
                f.writelines([f"  {g[v]:.15E}\n" for g in gas])

    def owner_of(cell):
        """(block, its local cell) of the global cell, or None."""
        for c, (lo, hi) in enumerate(boxes, 1):
            if all(lo[a] <= cell[a] < hi[a] for a in range(3)):
                return c, tuple(cell[a] - lo[a] + 1 for a in range(3))
        return None
    xmin = min(lo[0] for lo, _ in boxes)
    data = mbc.inlet_data(mbc.KV, mbc.KT, mbc.RP)
    with open(os.path.join(dd, "INPUT", "bc.txt"), "w") as f:
        for b, (lo, hi) in enumerate(boxes, 1):
            nc = [hi[a] - lo[a] for a in range(3)]
            for face in range(1, 7):
                ax, side = (face - 1) // 2, (face - 1) % 2
                tang = [a for a in range(3) if a != ax]
                for n in range(1, nc[tang[1]] + 1):
                    for m in range(1, nc[tang[0]] + 1):
                        loc = [0, 0, 0]
                        loc[tang[0]], loc[tang[1]] = m, n
                        loc[ax] = nc[ax] if side else 1
                        out = [lo[a] + loc[a] - 1 for a in range(3)]
                        out[ax] += 1 if side else -1
                        hit = owner_of(out)
                        code = 101 if hit else (401 if inlet and face == 1 and lo[0] == xmin else
                                                codes.get((b, face), 400))
                        f.write(f"   {b:6d}{face:6d}{m:6d}{n:6d}{1:6d}{code:6d}\n")
                        if hit:
                            cb, cc = hit
                            f.write(f"   {cb:6d}{cc[0]:6d}{cc[1]:6d}{cc[2]:6d}{face + 1 if side == 0 else face - 1:6d}"
                                    f"{1:6d}{0:6d}{0:6d}{1:6d}\n")
                        elif code == 401:
                            f.write(data)
    bc401.convert(os.path.join(dd, "INPUT", "bc.txt"), quiet=True)
    for fn in ("phase.txt", "properties.dat"):
        shutil.copy(os.path.join(TESTS, "standard", "drag-stokes", "INPUT", fn), os.path.join(dd, "INPUT"))
    open(os.path.join(dd, "input.ini"), "w").write(ini)


def case_deck(dd, case, extra=""):
    """A stored case's INPUT/ (copied, links followed), input.ini (plus extra) and population file pop.txt in dd."""
    shutil.rmtree(dd, ignore_errors=True)
    os.makedirs(os.path.join(dd, "OUTPUT"))
    src = os.path.join(TESTS, case)
    shutil.copytree(os.path.realpath(os.path.join(src, "INPUT")), os.path.join(dd, "INPUT"))
    open(os.path.join(dd, "input.ini"), "w").write(open(os.path.realpath(os.path.join(src, "input.ini"))).read() + extra)
    if os.path.isfile(os.path.join(src, "pop.txt")):
        shutil.copy(os.path.join(src, "pop.txt"), dd)


def launch(mpiexec, flag, n, cmd, cwd, log, timeout=None, threads=1):
    """cmd at n ranks x threads in cwd (n = 0: no mpiexec); stdout and stderr in cwd/<log>.out, .err; (rc, text).
    timeout [s]: a run still going then is killed with its process group, rc None."""
    full = list(cmd) if n == 0 else [mpiexec, flag, str(n)] + list(cmd)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), KMP_STACKSIZE="100M")
    with open(os.path.join(cwd, log + ".out"), "w") as o, open(os.path.join(cwd, log + ".err"), "w") as e:
        p = subprocess.Popen(full, cwd=cwd, stdout=o, stderr=e, env=env, start_new_session=True)
        try:
            rc = p.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            p.wait()
            rc = None
    return rc, open(os.path.join(cwd, log + ".out")).read() + open(os.path.join(cwd, log + ".err")).read()


def stop_line(text):
    """The run's own stop: its first ABORT or runtime-error line, else its first [FAIL] line (the reason a bare ERROR
    STOP follows), else its first ERROR STOP line, else its last line that starts with 'IGLOO:', else its last line."""
    lines = text.splitlines()
    for keys in (("ABORT", "runtime error"), ("[FAIL]",), ("ERROR STOP", "Error termination")):
        for ln in lines:
            if any(k in ln for k in keys):
                return ln.strip()[:240]
    named = [ln for ln in lines if ln.strip().startswith("IGLOO:")]
    if named:
        return named[-1].strip()[:240]
    return text.strip().split("\n")[-1][:200] if text.strip() else ""


def witness(text, n):
    """The run reported n ranks (the library's line, or the driver's when it calls no set-up)."""
    return n <= 1 or ("MPI ranks = %d" % n) in text


def same_file(a, b):
    """(equal, first differing line number or None) of two text files."""
    la, lb = open(a).read().split("\n"), open(b).read().split("\n")
    for k, (x, y) in enumerate(zip(la, lb), 1):
        if x != y:
            return False, k
    return len(la) == len(lb), None if len(la) == len(lb) else min(len(la), len(lb)) + 1

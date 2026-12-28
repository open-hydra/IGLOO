#!/usr/bin/env python3
"""Shared steps of the block-mode gates (tests/mpi/block-*): a deck built at test time from tools/make_box_case.py
or copied from a stored case, a run under mpiexec at n ranks x 1 thread, the rank witness, and file comparisons."""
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

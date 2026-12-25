#!/usr/bin/env python3
"""Shared steps of the block-mode gates (tests/mpi/block-*): a deck built at test time from tools/make_box_case.py
or copied from a stored case, a run under mpiexec at n ranks x 1 thread, the rank witness, and file comparisons."""
import os
import shutil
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


def case_deck(dd, case, extra=""):
    """A stored case's INPUT/ (copied, links followed) and input.ini (plus extra) in dd."""
    shutil.rmtree(dd, ignore_errors=True)
    os.makedirs(os.path.join(dd, "OUTPUT"))
    src = os.path.join(TESTS, case)
    shutil.copytree(os.path.realpath(os.path.join(src, "INPUT")), os.path.join(dd, "INPUT"))
    open(os.path.join(dd, "input.ini"), "w").write(open(os.path.realpath(os.path.join(src, "input.ini"))).read() + extra)


def launch(mpiexec, flag, n, cmd, cwd, log):
    """cmd at n ranks x 1 thread in cwd (n = 0: no mpiexec); stdout and stderr in cwd/<log>.out, .err; (rc, text)."""
    full = list(cmd) if n == 0 else [mpiexec, flag, str(n)] + list(cmd)
    env = dict(os.environ, OMP_NUM_THREADS="1", KMP_STACKSIZE="100M")
    with open(os.path.join(cwd, log + ".out"), "w") as o, open(os.path.join(cwd, log + ".err"), "w") as e:
        rc = subprocess.call(full, cwd=cwd, stdout=o, stderr=e, env=env)
    return rc, open(os.path.join(cwd, log + ".out")).read() + open(os.path.join(cwd, log + ".err")).read()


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

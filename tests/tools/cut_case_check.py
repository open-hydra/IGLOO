#!/usr/bin/env python3
"""Shared readers of the cut-overlap e2e cases (infrastructure/cut-box-*): the run log's cut-overlap lines, the
BLOCK-packed field files, and the box run as one block (the twin) that check.py runs with the case's input.ini.

    zones(path)            -> (variable names, [(ni, nj, nk, {cell variable: values, i fastest})] per zone)
    cell(zone, name, i, j, k)  one cell value (1-based indices)
    composite(log)         -> (raw[5], final[5]) of the line `[IGLOO] cut-overlap: deposited composite ...`
    crossings(log)         -> (entries, exits, retired, lost) of the line `[IGLOO] cut-overlap: <n> entries ...`
    run_twin(here, igloo)  -> (ref dir, exit code): the box as one block (make_cut_case.twin), this input.ini
    rows(path, skip)       -> sorted data rows of a particle file, the rows whose X is in skip left out
    exits(path)            -> the exit records (x, y, z, T, |u|, angle, mdot, Af, ID)
"""
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_cut_case as mc  # noqa: E402

SETUP = re.compile(r"\[IGLOO\] cut-overlap: \d+ pair")
COMPOSITE = re.compile(r"\[IGLOO\] cut-overlap: deposited composite \(mass, momentum, energy\): raw(.*) final(.*)")
CROSSINGS = re.compile(r"\[IGLOO\] cut-overlap: (\d+) entries into an owner block, (\d+) exits from it, (\d+) parcels "
                       r"located in a retired cell or handed to H at a 106 facelet, (\d+) lost at a 106 facelet")
STUCK = re.compile(r"stuck in cell|no net progress|outer maxIter")


def zones(path):
    """BLOCK-packed Tecplot file: (names, [(ni, nj, nk, {cell variable: values, i fastest})] per zone)."""
    txt = open(path).read()
    names = re.search(r"VARIABLES\s*=(.*?)\n", txt).group(1).split()
    out = []
    for part in re.split(r"\n\s*ZONE", txt)[1:]:
        head, body = part.split("\n", 1)
        I, J, K = (int(re.search(r"\b%s\s*=\s*(\d+)" % c, head).group(1)) for c in "IJK")
        a, b = (int(x) for x in re.search(r"\[(\d+)-(\d+)\]\s*=\s*CELLCENTERED", head).groups())
        vals = [float(v) for v in body.split()]
        nnode, ncell = I * J * K, (I - 1) * (J - 1) * (K - 1)
        cells, pos = {}, 0
        for k, name in enumerate(names, 1):
            n = ncell if a <= k <= b else nnode
            if a <= k <= b:
                cells[name] = vals[pos:pos + n]
            pos += n
        if pos != len(vals):
            raise ValueError(f"{path}: {len(vals)} values, the layout needs {pos}")
        out.append((I - 1, J - 1, K - 1, cells))
    return names, out


def cell(zone, name, i, j, k):
    ni, nj, nk, cells = zone
    return cells[name][((k - 1) * nj + j - 1) * ni + i - 1]


def composite(log):
    m = [COMPOSITE.search(ln) for ln in log.split("\n")]
    m = [x for x in m if x]
    if len(m) != 1:
        return None
    return [float(v) for v in m[0].group(1).split()], [float(v) for v in m[0].group(2).split()]


def crossings(log):
    m = [CROSSINGS.search(ln) for ln in log.split("\n")]
    m = [x for x in m if x]
    if len(m) != 1:
        return None
    return tuple(int(v) for v in m[0].groups())


def run_twin(here, igloo, ini=None):
    """The box of the cut cases as one block, written as they write their block G (make_cut_case.twin: the same
    nodes, inlet records and gas), the case's input.ini (or the text ini), run into <here>/ref-1blk/."""
    ref = os.path.join(here, "ref-1blk")
    shutil.rmtree(ref, ignore_errors=True)
    os.makedirs(os.path.join(ref, "OUTPUT"))
    mc.twin(os.path.join(ref, "INPUT"))
    common = os.path.join(HERE, "..", "common")
    for f in ("phase.txt", "properties.dat"):
        os.symlink(os.path.join(common, f), os.path.join(ref, "INPUT", f))
    if ini is None:
        shutil.copy(os.path.join(here, "input.ini"), ref)
    else:
        with open(os.path.join(ref, "input.ini"), "w") as f:
            f.write(ini)
    with open(os.path.join(ref, "run_out.txt"), "w") as out, open(os.path.join(ref, "run_err.txt"), "w") as err:
        r = subprocess.run([igloo], cwd=ref, stdout=out, stderr=err)
    return ref, r.returncode


def rows(path, skip=()):
    out = []
    for ln in open(path).read().split("\n"):
        t = ln.split()
        if not t or not re.match(r"^-?\d", t[0]):
            continue
        if t[0] in skip:
            continue
        out.append(ln)
    return sorted(out)


def exits(path):
    out = []
    for ln in open(path).read().split("\n"):
        t = ln.split()
        if len(t) != 11:
            continue
        try:
            out.append([float(x) for x in t[:8]] + [int(t[8])])
        except ValueError:
            pass
    return out


def igloo_exe(here):
    return os.environ.get("IGLOO_EXE", os.path.abspath(os.path.join(here, "..", "..", "..", "bin", "IGLOO")))

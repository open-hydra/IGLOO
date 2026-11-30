#!/usr/bin/env python3
"""Writes the gas-file refusal fixtures:

  gas-no-density/INPUT/solfile.tec  a 2x2x2 box (tools/make_box_case.py --nx 2 --ny 2 --nz 2) whose density
                                    variable "Roi( 1 )" is renamed "Q( 1 )": no Roi( or rho( variable left.
  delta-march-nonfinite/INPUT/      the same box with its gas viscosity "MIL" 0 in every cell (gas speed 10 m/s),
    solfile.tec, bc.txt             and its four inlet records coded 411, field 2 (the injection length delta)
                                    1.0e-3 m: Stokes's relaxation time is not finite, nor the speed ratio over delta.

Run from tests/infrastructure/refusals/; the output is committed."""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
BOX = os.path.join(HERE, "..", "..", "tools", "make_box_case.py")
OLD, NEW = '"Roi( 1 )"', '"Q( 1 )"'


def zero_viscosity(lines):
    """The BLOCK data's "MIL" values (cell-centred, after the nodal X, Y, Z) set to 0."""
    var = [i for i, ln in enumerate(lines) if ln.lstrip().upper().startswith("VARIABLES")][0]
    names = [t.strip().strip('"') for t in lines[var].split("=", 1)[1].split(",")]
    zone = [ln for ln in lines if "I=" in ln and "J=" in ln][0]
    ni, nj, nk = (int(zone.split(c + "=")[1].split(",")[0]) for c in "IJK")
    nnode, ncell = ni*nj*nk, (ni - 1)*(nj - 1)*(nk - 1)
    first = [i for i, ln in enumerate(lines) if i > var and ln.strip()[:1] in "0123456789-+."][0]
    assert all(len(ln.split()) == 1 for ln in lines[first:]) and len(lines) - first == 3*nnode + (len(names) - 3)*ncell
    start = first + 3*nnode + (names.index("MIL") - 3)*ncell
    assert all(float(ln) > 0.0 for ln in lines[start:start + ncell])
    return lines[:start] + ["  0.000000000000000E+00\n"]*ncell + lines[start + ncell:]


def as_411(lines, delta):
    """Every 401 record coded 411, its field 2 the injection length delta."""
    out, n = [], 0
    for i, ln in enumerate(lines):
        t = ln.split()
        if len(t) == 6 and t[5] == "401":
            ln = ln[:ln.rindex(t[5])] + "411\n"
        elif i > 0 and lines[i - 1].split()[-1:] == ["401"] and len(lines[i - 1].split()) == 6:
            k = ln.index(t[1], ln.index(t[0]) + len(t[0]))
            ln = ln[:k] + delta + ln[k + len(t[1]):]
            n += 1
        out.append(ln)
    return out, n


def main():
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable, BOX, tmp, "--nx", "2", "--ny", "2", "--nz", "2"], check=True,
                       stdout=subprocess.DEVNULL)
        lines = open(os.path.join(tmp, "solfile.tec")).readlines()
        bc = open(os.path.join(tmp, "bc.txt")).readlines()
    d = os.path.join(HERE, "delta-march-nonfinite", "INPUT")
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "solfile.tec"), "w").writelines(zero_viscosity(lines))
    bc, n = as_411(bc, "1.0000000000000000E-03")
    assert n == 4
    open(os.path.join(d, "bc.txt"), "w").writelines(bc)
    print("delta-march-nonfinite/INPUT: the gas viscosity MIL 0 in every cell, %d inlet records coded 411 "
          "(delta 1.0e-3 m)" % n)
    var = [i for i, ln in enumerate(lines) if ln.lstrip().upper().startswith("VARIABLES")]
    assert len(var) == 1 and lines[var[0]].count(OLD) == 1
    lines[var[0]] = lines[var[0]].replace(OLD, NEW)
    assert not any("Roi(" in ln or "rho(" in ln for ln in lines)
    d = os.path.join(HERE, "gas-no-density", "INPUT")
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "solfile.tec"), "w").writelines(lines)
    print("gas-no-density/INPUT/solfile.tec: the density variable %s renamed %s" % (OLD, NEW))


if __name__ == "__main__":
    main()

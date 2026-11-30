#!/usr/bin/env python3
"""inlet-delta-u0 fixture: a 2x2x2 box with the gas at rest (tools/make_box_case.py --nx 2 --ny 2 --nz 2 --ug 0) whose
four inlet records are coded 411 (a 401 whose field 2 is the injection length delta), delta = 1.0e-3 m.
Run from anywhere: writes INPUT/solfile.tec and INPUT/bc.txt beside this file."""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
BOX = os.path.join(HERE, "..", "..", "tools", "make_box_case.py")
DELTA = "1.0000000000000000E-03"


def as_411(lines):
    """Every 401 record coded 411, its field 2 delta."""
    out, n = [], 0
    for i, ln in enumerate(lines):
        t = ln.split()
        if len(t) == 6 and t[5] == "401":
            ln = ln[:ln.rindex(t[5])] + "411\n"
        elif i > 0 and lines[i - 1].split()[-1:] == ["401"] and len(lines[i - 1].split()) == 6:
            k = ln.index(t[1], ln.index(t[0]) + len(t[0]))
            ln = ln[:k] + DELTA + ln[k + len(t[1]):]
            n += 1
        out.append(ln)
    return out, n


def main():
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable, BOX, tmp, "--nx", "2", "--ny", "2", "--nz", "2", "--ug", "0"], check=True,
                       stdout=subprocess.DEVNULL)
        sol = open(os.path.join(tmp, "solfile.tec")).read()
        bc, n = as_411(open(os.path.join(tmp, "bc.txt")).readlines())
    assert n == 4
    open(os.path.join(HERE, "INPUT", "solfile.tec"), "w").write(sol)
    open(os.path.join(HERE, "INPUT", "bc.txt"), "w").writelines(bc)
    print(f"[ok] INPUT/solfile.tec (gas at rest), INPUT/bc.txt: {n} inlet records coded 411, delta {DELTA} m")


if __name__ == "__main__":
    main()

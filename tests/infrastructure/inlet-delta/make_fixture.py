#!/usr/bin/env python3
"""inlet-delta fixture: drag-stokes's box with inlet rows coded 411 and 413 (a 401 and a 403 whose field 2 is the
injection length delta [m]) beside a 401 and a 403 row (INPUT/solfile.tec is drag-stokes's).

  row j = 1  411: drag-stokes's 401 payload (krho, kT = 1, G = 0) with field 2 delta = 1.0e-3 m
  row j = 2  401: drag-stokes's payload, kV = 0.1
  row j = 3  413: gp = 2.0 kg/(m^2 s), Tp = 350 K, field 2 delta = 2.0e-4 m
  row j = 4  413: the same, delta = 2.0e-3 m
  row j = 5  403: gp = 2.0 kg/(m^2 s), kV = 0.5, Tp = 350 K
delta is written ES24.16 like ATLAS's fields. Run from anywhere: writes INPUT/bc.txt beside this file.
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "..", "standard", "drag-stokes", "INPUT", "bc.txt")
# fields 3-9 of a 403 line (the tail after field 2)
TAIL403 = "   normal,   normal,   3.50000E+02   5.94500E-06   0.00000E+00   Dirac   0.00000E+00"
# row j -> (code, field 2: delta [m] for 411/413, kV for 401/403; None keeps drag-stokes's)
ROWS = {1: (411, 1.0e-3), 2: (401, None), 3: (413, 2.0e-4), 4: (413, 2.0e-3), 5: (403, 0.5)}


def main():
    lines = open(SRC).read().splitlines()
    out, i, n = [], 0, 0
    while i < len(lines):
        t = lines[i].split()
        if len(t) == 6 and int(t[5]) == 401 and int(t[4]) == 1:
            code, f2 = ROWS[int(t[2])]
            pay = lines[i + 1].split()
            if code in (411, 401):
                if f2 is not None:
                    pay[1] = f"{f2:.16E}"
                payload = "   " + "   ".join(pay)
            else:
                payload = f"   2.00000E+00   {f2:.16E}" + TAIL403
            out.append(lines[i][:lines[i].rindex(t[5])] + f"{code:>3d}")
            out.append(payload)
            i += 2; n += 1
            continue
        out.append(lines[i]); i += 1
    path = os.path.join(HERE, "INPUT", "bc.txt")
    open(path, "w").write("\n".join(out) + "\n")
    print(f"[ok] {path}: {n} inlet records (row 1 411, row 2 401, rows 3-4 413, row 5 403)")


if __name__ == "__main__":
    main()

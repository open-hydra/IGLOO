#!/usr/bin/env python3
"""inlet-face-velocity fixture: drag-stokes's box (tests/tools/make_box_case.py) with a gas whose velocity varies along x
and has a uniform component along y, so that the face value of the gas velocity on the inlet differs from the value of
the injection cell in size and in direction:

  u(x) = U0 + A_U x  at each cell centre (x the centre's abscissa), v = V0, w = 0; density, temperature and the rest
  uniform (make_box_case.py's). The inlet face x = 0 takes, by the least-squares extrapolation that seeds mdotGas
  (initMdotGas), u_face = (U0, V0, 0) exactly for a field linear in x; the injection cell (centre x = DX/2) holds
  (U0 + A_U DX/2, V0, 0).

Inlet rows (j = 1..5, every k), drag-stokes's 401 payload (krho, kT = 1, rp = 5.945e-6 m, G = 0) unless said:
  row 1  401  kV = 0.5, direction normal
  row 2  401  kV = 0.5, alpha = 0.3 rad, beta = 0 (explicit angles)
  row 3  411  delta = 1.0e-3 m, direction normal
  row 4  411  delta = 5.0e-3 m, direction normal
  row 5  403  gp = 2.0 kg/(m^2 s), kV = 0.5, Tp = 600 K, direction normal (the gas velocity of the injection cell)
Run from anywhere: writes INPUT/solfile.tec and INPUT/bc.txt beside this file.
"""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "..", "tools")
U0, A_U, V0 = 8.0, 100.0, 3.0          # u = U0 + A_U x [m/s], v = V0 [m/s]
NX, NY, NZ = 60, 5, 5
DX = 0.15 / NX
TAIL403 = "   normal,   normal,   6.00000E+02   5.94500E-06   0.00000E+00   Dirac   0.00000E+00"
# row j -> (code, field 2, alpha, beta): None keeps the box's token
ROWS = {1: (401, 0.5, None, None), 2: (401, 0.5, 0.3, 0.0), 3: (411, 1.0e-3, None, None),
        4: (411, 5.0e-3, None, None), 5: (403, 0.5, None, None)}


def gas(lines):
    """The solfile with the u and v blocks of the cells replaced (BLOCK packing, one value per line)."""
    names = lines[1].split("=", 1)[1].replace('"', "").split(",")
    names = [n.strip() for n in names]
    nn, nc = (NX + 1) * (NY + 1) * (NZ + 1), NX * NY * NZ
    head = next(i for i, l in enumerate(lines) if l.strip().startswith(",DATAPACKING")) + 1
    out = lines[:]
    for var, value in (("U", lambda i: U0 + A_U * (i + 0.5) * DX), ("V", lambda i: V0)):
        k = names.index(var)
        start = head + 3 * nn + (k - 3) * nc
        for c in range(nc):
            out[start + c] = f"  {value(c % NX):.15E}"
    return out


def bc(lines):
    out, i, n = [], 0, 0
    while i < len(lines):
        t = lines[i].split()
        if len(t) == 6 and int(t[5]) == 401 and int(t[4]) == 1:
            code, f2, alpha, beta = ROWS[int(t[2])]
            pay = lines[i + 1].split()
            if code in (401, 411):
                pay[1] = f"{f2:.16E}"
                if alpha is not None:
                    pay[2], pay[3] = f"{alpha:.16E}", f"{beta:.16E}"
                payload = "   " + "   ".join(pay)
            else:
                payload = f"   2.00000E+00   {f2:.16E}" + TAIL403
            out.append(lines[i][:lines[i].rindex(t[5])] + f"{code:>3d}")
            out.append(payload)
            i += 2; n += 1
            continue
        out.append(lines[i]); i += 1
    return out, n


def main():
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable, os.path.join(TOOLS, "make_box_case.py"), tmp, "--ug", f"{U0}"], check=True,
                       stdout=subprocess.DEVNULL)
        sol = open(os.path.join(tmp, "solfile.tec")).read().splitlines()
        bcl = open(os.path.join(tmp, "bc.txt")).read().splitlines()
    os.makedirs(os.path.join(HERE, "INPUT"), exist_ok=True)
    open(os.path.join(HERE, "INPUT", "solfile.tec"), "w").write("\n".join(gas(sol)) + "\n")
    rows, n = bc(bcl)
    open(os.path.join(HERE, "INPUT", "bc.txt"), "w").write("\n".join(rows) + "\n")
    print(f"[ok] INPUT/solfile.tec (u = {U0} + {A_U} x, v = {V0}) and INPUT/bc.txt: {n} inlet records")


if __name__ == "__main__":
    main()

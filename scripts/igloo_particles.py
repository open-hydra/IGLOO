#!/usr/bin/env python3
"""Read IGLOO's binary particle files: <kind>-<material><tag>.bin, written with [IGLOO-IO] particle-format = binary.

    igloo_particles.py FILE.bin                 the header, the columns and the number of rows
    igloo_particles.py FILE.bin --to-tec OUT    the text file IGLOO writes with particle-format = ascii

As a module: `head, rows = read(path)`; rows is a numpy structured array, one field per column, in the file's order
(the text file's): `group` first, a trajectory's `parent` and `image` next, then the columns of the text file's
`variables=` line, named without their Tecplot markup (d<sub>p -> d_p, |u<sub>p</sub>| -> |u_p|, <greek>a</greek> ->
alpha). Integer columns (group, parent, image, ID, bc, plane, dir) are int64, the others float64.

Layout, little-endian (offsets in bytes):
     0  char[8]   magic IGLOOPRT
     8  int32     version (1)
    12  int32     stream: 1 trajectories, 2 outloc, 3 planes, 4 snapshot, 5 scatter, 6 injection
    16  int64     H, the header's size (a multiple of 8)
    24  int64     R, a row's size, 8 x C
    32  int32     C, columns
    36  int32     G, the material's groups (the text file's zones: one per group; trajectories one per parcel image)
    40  int32     Lm, Lt, Lz: the lengths of the material name, of the text file's variables= line, of the zone
                  line of a file with one zone (the scatter file, a time-accurate run's exit records; 0 for the others)
    52  int32     0
    56  C x 32    per column: char[16] name, char[8] numpy type (<i8 or <f8), char[8] the text file's edit descriptor
                  (Fw.d, Ew.dEe, ESw.dEe, Iw; '-' for a column the text file has in its zone lines)
        Lm+Lt+Lz  the material name, the variables= line, the zone line; zero bytes up to H
     H  rows: row k (from 0) at H + k R
"""
import math
import struct
import sys

import numpy as np

MAGIC = b"IGLOOPRT"
KINDS = {1: "trajectories", 2: "outloc", 3: "planes", 4: "snapshot", 5: "scatter", 6: "injection"}
INT_MISSING = -(2 ** 63 - 1)      # a non-ID integer field without an integer value: NaN, Inf, |x| >= 2**53


def read_header(data):
    """The header of a binary particle file's bytes, as a dict."""
    if data[:8] != MAGIC:
        raise ValueError("not an IGLOO binary particle file: no IGLOOPRT magic")
    version, stream = struct.unpack_from("<ii", data, 8)
    if version != 1:
        raise ValueError("binary particle file version %d, this reader knows 1" % version)
    hsize, rsize = struct.unpack_from("<qq", data, 16)
    ncol, ngroups, lm, lt, lz, _ = struct.unpack_from("<6i", data, 32)
    cols, p = [], 56
    for _ in range(ncol):
        name = data[p:p + 16].decode("ascii").rstrip(" ")
        dtype = data[p + 16:p + 24].decode("ascii").rstrip(" ")
        desc = data[p + 24:p + 32].decode("ascii").rstrip(" ")
        if dtype not in ("<i8", "<f8"):
            raise ValueError("column %s: type %r" % (name, dtype))
        cols.append((name, dtype, desc))
        p += 32
    mat = data[p:p + lm].decode("ascii")
    p += lm
    text = data[p:p + lt].decode("ascii")
    p += lt
    zone = data[p:p + lz].decode("ascii")
    p += lz
    if hsize % 8 or p > hsize or rsize != 8 * ncol or stream not in KINDS:
        raise ValueError("inconsistent header: H %d, R %d, C %d, stream %d" % (hsize, rsize, ncol, stream))
    return {"version": version, "stream": stream, "kind": KINDS[stream], "header_size": hsize, "row_size": rsize,
            "columns": cols, "groups": ngroups, "material": mat, "variables": text, "zone": zone}


def read(path):
    """(header, rows) of a binary particle file; the file must hold the header and whole rows only."""
    with open(path, "rb") as fh:
        data = fh.read()
    head = read_header(data)
    n, rem = divmod(len(data) - head["header_size"], head["row_size"])
    if rem or n < 0:
        raise ValueError("%s: %d bytes after the header, not whole rows of %d"
                         % (path, len(data) - head["header_size"], head["row_size"]))
    dt = np.dtype([(name, dtype) for name, dtype, _ in head["columns"]])
    head["rows"] = n
    return head, np.frombuffer(data, dtype=dt, count=n, offset=head["header_size"])


def _asterisks(w):
    return "*" * w


def fmt_value(x, desc):
    """One field as the text file prints it (descriptor Fw.d, Ew.dEe, ESw.dEe, Iw; gfortran's sign of -0.0)."""
    if desc[0] == "I":
        w = int(desc[1:])
        x = int(x)
        if x == INT_MISSING:
            return _asterisks(w) if w else "*"
        s = "%d" % x
        return s if w == 0 else (s.rjust(w) if len(s) <= w else _asterisks(w))
    x = float(x)
    if desc.startswith("ES"):
        kind, rest = "ES", desc[2:]
    else:
        kind, rest = desc[0], desc[1:]
    if "E" in rest:
        wd, e = rest.split("E")
        e = int(e)
    else:
        wd, e = rest, 0
    w, d = (int(v) for v in wd.split("."))
    if math.isnan(x) or math.isinf(x):
        s = "NaN" if math.isnan(x) else ("Infinity" if x > 0 else "-Infinity")
        if len(s) > w:
            s = "Inf" if x > 0 else "-Inf"
        return s.rjust(w) if len(s) <= w else _asterisks(w)
    neg = math.copysign(1.0, x) < 0
    if kind == "F":
        s = "%.*f" % (d, abs(x))
    else:
        if x == 0:
            digits, exp = "0" * (d + (1 if kind == "ES" else 0)), 0
        else:
            m, ex = ("%.*e" % (d - 1 if kind == "E" else d, abs(x))).split("e")
            digits, exp = m.replace(".", ""), int(ex) + (1 if kind == "E" else 0)
        if abs(exp) >= 10 ** e:
            return _asterisks(w)
        mant = ("0." + digits) if kind == "E" else (digits[0] + "." + digits[1:])
        s = "%sE%s%0*d" % (mant, "-" if exp < 0 else "+", e, abs(exp))
    if neg:
        s = "-" + s
    return s.rjust(w) if len(s) <= w else _asterisks(w)


def to_tec(head, rows, out):
    """Write the text file of the same stream: the variables= line, the zone lines, the rows."""
    cols = [(n, d) for n, _, d in head["columns"] if d != "-"]
    mat, kind = head["material"], head["kind"]

    def line(r):
        return "".join(fmt_value(r[n], d) for n, d in cols) + "\n"

    with open(out, "w") as fh:
        fh.write(head["variables"] + "\n")
        if kind == "scatter" or head["zone"]:
            fh.write(head["zone"] + "\n")
            for r in rows:
                fh.write(line(r))
        elif kind == "trajectories":
            k = 0
            while k < len(rows):
                g, i, img = rows[k]["group"], rows[k]["ID"], rows[k]["image"]
                j = k
                while j < len(rows) and (rows[j]["group"], rows[j]["ID"], rows[j]["image"]) == (g, i, img):
                    j += 1
                title = 'ZONE T="Mat %s Group%3d ID %d parent %d' % (mat, g, i, rows[k]["parent"])
                if img > 0:
                    title += " image %d" % img
                fh.write(title + '", I=%d, ZONETYPE=ORDERED, DATAPACKING=POINT\n' % (j - k))
                for r in rows[k:j]:
                    fh.write(line(r))
                k = j
        else:
            for g in range(1, head["groups"] + 1):
                fh.write('Zone T="Mat %s Group%3d"\n' % (mat, g))
                for r in rows[rows["group"] == g]:
                    fh.write(line(r))


def main(argv):
    if len(argv) not in (2, 4) or (len(argv) == 4 and argv[2] != "--to-tec"):
        print(__doc__.split("\n\n")[1])
        return 2
    head, rows = read(argv[1])
    if len(argv) == 4:
        to_tec(head, rows, argv[3])
        return 0
    print("%s of material %s: %d rows of %d bytes after a %d-byte header, %d group(s)"
          % (head["kind"], head["material"], head["rows"], head["row_size"], head["header_size"], head["groups"]))
    for n, t, d in head["columns"]:
        print("  %-16s %s  %s" % (n, t, d))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

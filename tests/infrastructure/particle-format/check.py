#!/usr/bin/env python3
"""
particle-format -- [IGLOO-IO] particle-format = binary against the text files of the same run.

tab-e2e's case (INPUT symlinked), every particle stream on: trajectories (adim columns, out-time), outloc, planes
(x = 0.05 m), snapshot (time-end 0.01 s), scatter, injection. This directory's run (the harness's, particle-format
absent) writes the text files; ref-binary/ (the same deck with particle-format = binary, the harness's thread count)
and ref-binary-omp1/ (the same at one thread) write the binary ones.

Gates
  PF0  both binary runs end normally; ref-binary/OUTPUT/ holds the six .bin files and no particle .dat
  PF1  each .bin: the IGLOOPRT magic, version 1, its stream's code, its size the header's plus whole rows
      (scripts/igloo_particles.py refuses any other), as many rows as the text file
  PF2  the header's variables= line is the text file's first line; its group count is the text file's zone count
      (outloc, planes, snapshot, injection); the scatter header's zone line is the scatter file's zone line
  PF3  every binary row against the text row at its place: the integer fields equal, each real field within half a
      unit of the printed token's last digit (F12.6, F10.6: 5e-7; E13.6E2: 5e-7 of the printed power of ten, up to
      5e-6 relative; ES16.8E2: 5e-9 relative at most) plus the token's parse (one double ulp); group, ID, parent and
      image those of the text zone that holds the row
  PF4  scripts/igloo_particles.py --to-tec of each .bin against the text file, line for line: header and zone lines
      equal; on a numeric line every token equal to the text's or both within their two half units of the last
      digit (each rounds the same binary value); the byte-identical lines are counted
  PF5  ref-binary-omp1's .bin files are ref-binary's byte for byte (the parcel order at every thread count)
"""
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import igloo_particles as ip  # noqa: E402

IGLOO = os.environ.get("IGLOO_EXE", os.path.abspath(os.path.join(HERE, "..", "..", "..", "bin", "IGLOO")))
MAT = "A"
KINDS = ("trajectories", "outloc", "planes", "snapshot", "scatter", "injection")
TRAJ_ZONE = re.compile(r'^ZONE T="Mat (\S+) Group\s*(\d+) ID (\d+) parent (\d+)(?: image (\d+))?", I=(\d+),')
ZONE = re.compile(r'^Zone T="Mat (\S+) Group\s*(\d+)"$')


def run_sibling(name, threads=None):
    ref = os.path.join(HERE, name)
    shutil.rmtree(ref, ignore_errors=True)
    os.makedirs(os.path.join(ref, "OUTPUT"))
    os.symlink(os.path.join(HERE, "INPUT"), os.path.join(ref, "INPUT"))
    with open(os.path.join(HERE, "input.ini")) as fh:
        text = fh.read()
    text = text.replace("[IGLOO-IO]\n", "[IGLOO-IO]\nparticle-format = binary\n", 1)
    with open(os.path.join(ref, "input.ini"), "w") as fh:
        fh.write(text)
    env = dict(os.environ)
    if threads:
        env["OMP_NUM_THREADS"] = str(threads)
    with open(os.path.join(ref, "run_out.txt"), "w") as out, open(os.path.join(ref, "run_err.txt"), "w") as err:
        r = subprocess.run([IGLOO], cwd=ref, stdout=out, stderr=err, env=env)
    return ref, r.returncode


def token_value(tok, desc):
    """(value, tolerance) of one printed field: half a unit of its last digit plus one double ulp of the parse."""
    t = tok.strip()
    if desc[0] == "I":
        return (None if set(t) == {"*"} else int(t)), 0.0
    if set(t) == {"*"}:
        return None, 0.0
    mant, _, ex = t.upper().partition("E")
    exp = int(ex) if ex else 0
    dec = len(mant.split(".")[1]) if "." in mant else 0
    v = float(t)
    return v, 0.5 * 10.0 ** (exp - dec) * (1.0 + 1e-12) + abs(v) * 2.0 ** -52


def split_row(line, cols):
    out, p = [], 0
    for _, d in cols:
        w = int(re.match(r"[A-Z]+(\d+)", d).group(1))
        out.append(line[p:p + w])
        p += w
    if p != len(line.rstrip("\n")):
        raise ValueError("a row of %d characters, the descriptors give %d" % (len(line.rstrip("\n")), p))
    return out


def compare(dat, head, rows, label):
    """PF2 and PF3 of one stream: the fails, the worst |b - t|/tol."""
    fails, worst = [], 0.0
    lines = open(dat).read().splitlines(True)
    cols = [(n, d) for n, _, d in head["columns"] if d != "-"]
    if lines[0].rstrip("\n") != head["variables"]:
        fails.append("PF2 %s: header line %r, the text's %r" % (label, head["variables"], lines[0].rstrip("\n")))
    kind = head["kind"]
    zones = [ln for ln in lines[1:] if ln.startswith(("Zone", "ZONE"))]
    if kind in ("outloc", "planes", "snapshot", "injection") and len(zones) != head["groups"]:
        fails.append("PF2 %s: %d groups in the header, %d zones in the text" % (label, head["groups"], len(zones)))
    if kind == "scatter" and (len(lines) < 2 or lines[1].rstrip("\n") != head["zone"]):
        fails.append("PF2 %s: the zone line %r is not the text's" % (label, head["zone"]))
    k, zone, nrow, asterisks = 0, None, 0, 0
    for ln in lines[1:]:
        if ln.startswith(("Zone", "ZONE")):
            zone = ln
            continue
        nrow += 1
        if k >= len(rows):
            continue
        r = rows[k]
        k += 1
        m = TRAJ_ZONE.match(zone) if kind == "trajectories" else ZONE.match(zone) if kind != "scatter" else None
        if kind == "trajectories":
            want = (int(m.group(2)), int(m.group(3)), int(m.group(4)), int(m.group(5) or 0))
            got = (int(r["group"]), int(r["ID"]), int(r["parent"]), int(r["image"]))
            if got != want:
                fails.append("PF3 %s row %d: (group, ID, parent, image) %s, the zone's %s" % (label, k, got, want))
        elif kind != "scatter" and int(r["group"]) != int(m.group(2)):
            fails.append("PF3 %s row %d: group %d, the zone's %s" % (label, k, r["group"], m.group(2)))
        for (name, desc), tok in zip(cols, split_row(ln, cols)):
            v, tol = token_value(tok, desc)
            b = r[name]
            if v is None:
                asterisks += 1
            elif desc[0] == "I":
                if int(b) != v:
                    fails.append("PF3 %s row %d %s: %d, the text's %d" % (label, k, name, b, v))
            elif abs(float(b) - v) > tol:
                fails.append("PF3 %s row %d %s: %.17g, the text's %s (tol %.3g)" % (label, k, name, b, tok, tol))
            elif tol > 0:
                worst = max(worst, abs(float(b) - v) / tol)
    if asterisks:
        fails.append("PF3 %s: %d fields printed as asterisks, not comparable" % (label, asterisks))
    if nrow != len(rows):
        fails.append("PF1 %s: %d binary rows, %d text rows" % (label, len(rows), nrow))
    return fails, worst


def main():
    fails = []
    refs = {}
    for name, threads in (("ref-binary", None), ("ref-binary-omp1", 1)):
        ref, rc = run_sibling(name, threads)
        refs[name] = ref
        if rc != 0:
            fails.append("PF0 %s: exit %d" % (name, rc))
    if fails:
        print("\n".join("[FAIL] " + f for f in fails))
        return 1
    out = os.path.join(refs["ref-binary"], "OUTPUT")
    dats = [f for f in os.listdir(out) if f.endswith(".dat")]
    if dats:
        fails.append("PF0 particle .dat files in a binary run: %s" % dats)
    for kind in KINDS:
        dat = os.path.join(HERE, "OUTPUT", "%s-%s.dat" % (kind, MAT))
        b = os.path.join(out, "%s-%s.bin" % (kind, MAT))
        if not os.path.isfile(b) or not os.path.isfile(dat):
            fails.append("PF0 %s or %s missing" % (b, dat))
            continue
        with open(b, "rb") as fh:
            raw = fh.read()
        try:
            head, rows = ip.read(b)
        except ValueError as e:
            fails.append("PF1 %s: %s" % (b, e))
            continue
        if head["kind"] != kind or head["version"] != 1 or head["material"] != MAT:
            fails.append("PF1 %s: kind %s, version %d, material %s" % (b, head["kind"], head["version"], head["material"]))
        if len(raw) != head["header_size"] + len(rows) * head["row_size"] or len(rows) == 0:
            fails.append("PF1 %s: %d bytes for %d rows" % (b, len(raw), len(rows)))
        f, worst = compare(dat, head, rows, kind)
        fails += f
        tec = b + ".tec"
        ip.to_tec(head, rows, tec)
        t_lines, d_lines = open(tec).read().splitlines(), open(dat).read().splitlines()
        same = sum(1 for x, y in zip(t_lines, d_lines) if x == y)
        heads_t = [x for x in t_lines if x.startswith(("Zone", "ZONE", " variables="))]
        heads_d = [x for x in d_lines if x.startswith(("Zone", "ZONE", " variables="))]
        if heads_t != heads_d or len(t_lines) != len(d_lines):
            fails.append("PF4 %s: --to-tec's header and zone lines are not the text file's" % kind)
        else:
            cols = [(n, d) for n, _, d in head["columns"] if d != "-"]
            for i, (x, y) in enumerate(zip(t_lines, d_lines)):
                if x == y or x.startswith(("Zone", "ZONE", " variables=")):
                    continue
                for (n, d), a, c in zip(cols, split_row(x, cols), split_row(y, cols)):
                    va, ta = token_value(a, d)
                    vc, tc = token_value(c, d)
                    if a != c and (va is None or vc is None or abs(va - vc) > ta + tc):
                        fails.append("PF4 %s line %d %s: %r, the text's %r" % (kind, i + 1, n, a, c))
        b1 = os.path.join(refs["ref-binary-omp1"], "OUTPUT", "%s-%s.bin" % (kind, MAT))
        if not os.path.isfile(b1) or open(b1, "rb").read() != raw:
            fails.append("PF5 %s: not the bytes of the one-thread run" % kind)
        print("  %-12s %6d rows of %3d bytes, header %4d bytes; worst |b-t|/tol %.3f; --to-tec lines identical %d/%d"
              % (kind, len(rows), head["row_size"], head["header_size"], worst, same, len(d_lines)))
    if fails:
        for f in fails[:40]:
            print("[FAIL] " + f)
        return 1
    print("[PASS] particle-format: the six binary files hold the text files' rows at their print precision, "
          "--to-tec writes their zones, and the bytes do not depend on the thread count")
    return 0


if __name__ == "__main__":
    sys.exit(main())

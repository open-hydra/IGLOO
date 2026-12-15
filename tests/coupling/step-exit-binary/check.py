#!/usr/bin/env python3
"""step-exit-binary: the exit records of a time-accurate run in binary (particle-format = binary).

Deck R (../step-restart: INPUT, pop.txt; this input.ini is its own with particle-format = binary): two of the five
parcels leave through x = 0.15 (bc 400), at steps 7 and 13 (step-restart's R2). 3 stages, dt 1e-4.
  X1  `run 3 1e-4 20 OUTPUT/full.bin` here and in OUTPUT/ascii/ (the same input.ini without particle-format):
      scripts/igloo_particles.py --to-tec of OUTPUT/outloc-A.bin is OUTPUT/ascii/OUTPUT/outloc-A.dat, byte for byte
  X2  the binary file: kind outloc, magic once, zone line 'Zone T="Mat A exits"', 2 rows, H + 2R bytes
  X3  `run 3 1e-4 10 OUTPUT/half.bin`, then `run 3 1e-4 10 OUTPUT/cont.bin OUTPUT/half.bin`: outloc-A.bin is X1's,
      byte for byte (the continuation appends rows, no second header)
  X4  a continuation onto an outloc-A.bin of another stream (X1's file with stream 5 in its header) stops with
      `holds no exit records of this run's columns` (exit code IGLOO_ERROR_STOP_RC), the file untouched

Usage: check.py <stepdrive> [--no-run]   (--no-run: judge the files already in OUTPUT/)
"""
import os
import shutil
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import igloo_particles as ipf
import step_tools as st

PAYLOAD = "holds no exit records of this run's columns"


def ascii_twin():
    d = os.path.join("OUTPUT", "ascii")
    os.makedirs(os.path.join(d, "OUTPUT"), exist_ok=True)
    ini = open(os.path.join(HERE, "input.ini")).read()
    assert "particle-format = binary\n" in ini
    open(os.path.join(d, "input.ini"), "w").write(ini.replace("particle-format = binary\n", ""))
    for f in ("INPUT", "pop.txt"):
        if not os.path.lexists(os.path.join(d, f)):
            os.symlink(os.path.realpath(os.path.join(HERE, f)), os.path.join(d, f))
    return d


def main():
    fails = []
    drv = sys.argv[1]
    run = "--no-run" not in sys.argv
    stop_rc = int(os.environ.get("IGLOO_ERROR_STOP_RC", "128"))
    if run:
        d = ascii_twin()
        here = os.getcwd()
        os.chdir(d)
        st.run(drv, ["run", 3, 1e-4, 20, "OUTPUT/full.bin"], "ascii", threads=1, fails=fails)
        os.chdir(here)
        st.run(drv, ["run", 3, 1e-4, 20, "OUTPUT/full.bin"], "full", threads=1, fails=fails)
        shutil.copy("OUTPUT/outloc-A.bin", "OUTPUT/full-outloc-A.bin")
        st.run(drv, ["run", 3, 1e-4, 10, "OUTPUT/half.bin"], "half", threads=1, fails=fails)
        st.run(drv, ["run", 3, 1e-4, 10, "OUTPUT/cont.bin", "OUTPUT/half.bin"], "cont", threads=1, fails=fails)
        shutil.copy("OUTPUT/outloc-A.bin", "OUTPUT/cont-outloc-A.bin")
        full = open("OUTPUT/full-outloc-A.bin", "rb").read()
        bad = full[:12] + struct.pack("<i", 5) + full[16:]
        open("OUTPUT/outloc-A.bin", "wb").write(bad)
        open("OUTPUT/planted-outloc-A.bin", "wb").write(bad)
        rc, _, err, _ = st.run(drv, ["run", 3, 1e-4, 10, "OUTPUT/x.bin", "OUTPUT/half.bin"], "planted",
                               expect_rc=None)
        open("OUTPUT/planted.rc", "w").write("%d\n" % rc)
    full = open("OUTPUT/full-outloc-A.bin", "rb").read()
    head, rows = ipf.read("OUTPUT/full-outloc-A.bin")
    ipf.to_tec(head, rows, "OUTPUT/full-outloc-A.from-bin.dat")
    text = open(os.path.join("OUTPUT", "ascii", "OUTPUT", "outloc-A.dat"), "rb").read()
    conv = open("OUTPUT/full-outloc-A.from-bin.dat", "rb").read()
    print("  X1 text %d bytes, converted %d bytes, equal %s" % (len(text), len(conv), text == conv))
    if text != conv:
        fails.append("X1 the converted binary exit file differs from the text one")
    print("  X2 kind %s, zone %r, rows %d, size %d = %d + %d x %d, magic %d time(s)" % (
        head["kind"], head["zone"], head["rows"], len(full), head["header_size"], head["rows"], head["row_size"],
        full.count(b"IGLOOPRT")))
    if head["kind"] != "outloc" or head["zone"] != 'Zone T="Mat A exits"' or head["rows"] != 2 or \
            len(full) != head["header_size"] + 2 * head["row_size"] or full.count(b"IGLOOPRT") != 1:
        fails.append("X2 the binary exit file's header or row count")
    if open("OUTPUT/cont-outloc-A.bin", "rb").read() != full:
        fails.append("X3 the continued binary exit file differs from the one-go run's")
    rc = int(open("OUTPUT/planted.rc").read())
    err = open("OUTPUT/planted.err").read() if os.path.isfile("OUTPUT/planted.err") else ""
    print("  X4 exit %d (expected %d), payload %s" % (rc, stop_rc, PAYLOAD in err))
    if rc != stop_rc or PAYLOAD not in err:
        fails.append("X4 a continuation onto another stream's file: exit %d, payload %s" % (rc, PAYLOAD in err))
    if open("OUTPUT/outloc-A.bin", "rb").read() != open("OUTPUT/planted-outloc-A.bin", "rb").read():
        fails.append("X4 the planted file was changed")
    if fails:
        for f in fails:
            print("[FAIL] " + f)
        sys.exit(1)
    print("[PASS] step-exit-binary: binary exit records, one header, appended on a continuation, the text file's rows")


main()

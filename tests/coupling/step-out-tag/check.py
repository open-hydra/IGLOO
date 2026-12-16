#!/usr/bin/env python3
"""step-out-tag: the outputs of a time-accurate run take set_output's choice and tag (stepdrive out).

Deck R (step-restart's input.ini, INPUT and pop.txt: five parcels, Stokes drag and heat), 10 steps of 1e-4 s with 3
stages, an output after every 5th step, each leg at OMP_NUM_THREADS=1 (source files compared byte for byte) and kept
in OUTPUT/<leg>/:
  G1  number, the run's last write untagged: tags -1 and '' (in that order), no other
  G2  keep (sol-overwrite = true): tag '' only; its files the bytes of G1's untagged ones
  G3  none (a coupler that never calls set_output): tag '' only, the same bytes
  G4  off (set_output(.false., tag)): no file of any kind; one ' [IGLOO] writeout: set_output asks for no file' a write
  G5  number, a write due at the last step and then the run's last write: tags -1, -2, '' ; -2's files the bytes of
      the untagged ones (no step between)
  G6  reset (no set_output call, reset_state before each step: the documented route): tag '' only, G1's bytes
Every kind of KINDS (the source and the snapshot files) is checked for the same tags; the log's OUT lines give the
tags in the order written.

Usage: check.py <stepdrive> [--no-run]   (--no-run: judge the OUTPUT/<leg>/ directories already there)
"""
import glob
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

KINDS = [("source", ".tec"), ("snapshot-A", ".dat")]
# leg, rule, last, the tags of the log's OUT lines in order, the tags of the files written
LEGS = [("G1", "number", 1, ["-1", ""], {"-1", ""}), ("G2", "keep", 1, ["", ""], {""}),
        ("G3", "none", 1, ["", ""], {""}), ("G4", "off", 1, ["-1", ""], set()),
        ("G5", "number", 2, ["-1", "-2", ""], {"-1", "-2", ""}), ("G6", "reset", 1, ["", ""], {""})]
NOFILE = " [IGLOO] writeout: set_output asks for no file"


def tags_of(d, stem, ext):
    """The tags of the files <stem><tag><ext> in d: '' or -<n>."""
    out = set()
    for f in glob.glob(os.path.join(d, stem + "*" + ext)):
        t = os.path.basename(f)[len(stem):-len(ext)]
        if re.fullmatch(r"(-\d+)?", t):
            out.add(t)
    return out


def main():
    fails = []
    drv = sys.argv[1]
    if "--no-run" not in sys.argv:
        for leg, rule, last, _, _ in LEGS:
            st.run(drv, ["out", 3, 1e-4, 10, 5, rule, last, 0, 0, "OUTPUT/end.bin"], leg, threads=1, fails=fails)
            d = os.path.join("OUTPUT", leg)
            os.makedirs(d, exist_ok=True)
            for f in os.listdir("OUTPUT"):
                if os.path.isfile(os.path.join("OUTPUT", f)):
                    shutil.move(os.path.join("OUTPUT", f), os.path.join(d, f))
    for leg, rule, last, want, files in LEGS:
        d = os.path.join("OUTPUT", leg)
        log = open(os.path.join(d, "step-log.txt")).read().splitlines() if os.path.isfile(
            os.path.join(d, "step-log.txt")) else []
        written = [ln.split("|")[1] for ln in log if ln.startswith("OUT ")]
        if written != want:
            fails.append("%s (%s): the log's OUT tags %r, expected %r" % (leg, rule, written, want))
        for stem, ext in KINDS:
            got = tags_of(d, stem, ext)
            exp = files
            print("  %s %-6s %-10s tags %s" % (leg, rule, stem, sorted(got)))
            if got != exp:
                fails.append("%s (%s): %s files with tags %r, expected %r" % (leg, rule, stem, sorted(got),
                                                                               sorted(exp)))
        if rule == "off":
            out = open(os.path.join(d, leg + ".out")).read() if os.path.isfile(os.path.join(d, leg + ".out")) else ""
            n = sum(1 for ln in out.splitlines() if ln.rstrip() == NOFILE)
            if n != len(want):
                fails.append("%s: %d lines %r, expected %d" % (leg, n, NOFILE.strip(), len(want)))
    for stem, ext in KINDS:
        ref = os.path.join("OUTPUT", "G1", stem + ext)
        pairs = [(os.path.join("OUTPUT", g, stem + ext), ref) for g in ("G2", "G3", "G6")]
        pairs.append((os.path.join("OUTPUT", "G5", stem + "-2" + ext), os.path.join("OUTPUT", "G5", stem + ext)))
        for a, b in pairs:
            if os.path.isfile(a) and os.path.isfile(b) and open(a, "rb").read() != open(b, "rb").read():
                fails.append("%s differs from %s" % (a, b))
    if fails:
        for f in fails:
            print("[FAIL] " + f)
        sys.exit(1)
    print("[PASS] step-out-tag: the tags and the choice of set_output reach every output of a time-accurate run")


main()

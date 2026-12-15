#!/usr/bin/env python3
"""out-sweep-stop -- the size stop of the particle files in a sweep that writes no file (obj_IGLOO%set_output).

A parcel that never leaves makes more than 1 GiB of records of one stream. tests/support/outsweep.f90 runs the case
twice: here `outsweep first` (sweep 0 writes no file), in ref-all/ `outsweep all` (every sweep written). Each run's
exit code is in OUTPUT/rc.txt, its printed lines in run_out.txt and run_err.txt.
  G1  both runs stop, with the same non-zero exit code, on the line `IGLOO: parcel <id> made more than 1 GiB of
      <stream> records in one sweep`, the same parcel and stream
  G2  both stop in sweep 0: the last sweep banner printed is sweep 0's and OUTPUT/mem-0.bin was never written; here
      sweep 0 printed the notice of a sweep without files and left no particle file

Usage: check_outsweep_stop.py
"""
import glob
import os
import re
import sys

STOP = re.compile(r"IGLOO: parcel (\d+) made more than 1 GiB of (\w+) records in one sweep")
BANNER = re.compile(r" ======== outsweep: SWEEP (\d) ========")
NOTICE = " [IGLOO] this sweep writes no particle or grid file"
fails = []


def run_of(d):
    try:
        rc = int(open(os.path.join(d, "OUTPUT", "rc.txt")).read().split()[0])
    except (OSError, ValueError, IndexError):
        rc = None
    out = open(os.path.join(d, "run_out.txt"), errors="replace").read()
    err = open(os.path.join(d, "run_err.txt"), errors="replace").read()
    m = STOP.search(out + err)
    banners = BANNER.findall(out)
    return {"rc": rc, "stop": m.groups() if m else None, "last": banners[-1] if banners else None, "out": out,
            "mem0": os.path.exists(os.path.join(d, "OUTPUT", "mem-0.bin"))}


here, ref = run_of("."), run_of("ref-all")
for name, r in (("non-writing", here), ("reference", ref)):
    print("  %s run: exit %s, stop %s, last sweep %s, mem-0.bin %s" % (name, r["rc"], r["stop"], r["last"],
                                                                        "written" if r["mem0"] else "absent"))
    if not r["rc"] or r["stop"] is None:
        fails.append("G1 the %s run exited %s without the size stop" % (name, r["rc"]))
    if r["last"] != "0" or r["mem0"]:
        fails.append("G2 the %s run did not stop in sweep 0 (last sweep %s)" % (name, r["last"]))
if here["rc"] != ref["rc"] or here["stop"] != ref["stop"]:
    fails.append("G1 the runs differ: exit %s and stop %s here, exit %s and stop %s in the reference"
                 % (here["rc"], here["stop"], ref["rc"], ref["stop"]))
if NOTICE not in here["out"].split(" ======== outsweep: SWEEP 1")[0]:
    fails.append("G2 sweep 0 printed no notice of a sweep without files")
files = [f for f in glob.glob("OUTPUT/*") if os.path.basename(f) not in ("rc.txt",)
         and not os.path.basename(f).startswith("mem-")]
if files:
    fails.append("G2 OUTPUT/ holds particle files: %s" % sorted(files))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] out-sweep-stop: the sweep without files stops on the parcel and stream (%s, %s) of the written sweep"
      % here["stop"])

#!/usr/bin/env python3
"""field-format-szplt (TecIO builds only): field-format = szplt writes OUTPUT/source.szplt and no source.tec.

  Z0  the run ends normally (the harness); OUTPUT/source.szplt exists and is not empty; no OUTPUT/source.tec
  Z1  the file starts with TecIO's SZL header text `#!SZPLT` (TecIO's "#!" SZPLT_FILE_TYPE, TecioSZL.cpp)
  Z2  ref-ascii/ (the same deck with field-format absent) wrote source.tec, for a reading by hand with Tecplot
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
IGLOO = os.environ.get("IGLOO_EXE", os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "bin", "IGLOO")))
fails = []
p = os.path.join(HERE, "OUTPUT", "source.szplt")
if not os.path.isfile(p) or os.path.getsize(p) == 0:
    fails.append("Z0 %s missing or empty" % p)
elif not open(p, "rb").read(7) == b"#!SZPLT":
    fails.append("Z1 %s does not start with #!SZPLT" % p)
if os.path.exists(os.path.join(HERE, "OUTPUT", "source.tec")):
    fails.append("Z0 a source.tec beside the .szplt")
ref = os.path.join(HERE, "ref-ascii")
shutil.rmtree(ref, ignore_errors=True)
os.makedirs(os.path.join(ref, "OUTPUT"))
os.symlink(os.path.join(HERE, "INPUT"), os.path.join(ref, "INPUT"))
text = open(os.path.join(HERE, "input.ini")).read().replace("field-format = szplt\n", "")
open(os.path.join(ref, "input.ini"), "w").write(text)
with open(os.path.join(ref, "run_out.txt"), "w") as fo, open(os.path.join(ref, "run_err.txt"), "w") as fe:
    rc = subprocess.run([IGLOO], cwd=ref, stdout=fo, stderr=fe).returncode
if rc != 0 or not os.path.isfile(os.path.join(ref, "OUTPUT", "source.tec")):
    fails.append("Z2 the ascii sibling: exit %d, source.tec %s" % (rc, "missing"))
if fails:
    print("\n".join("[FAIL] " + f for f in fails))
    sys.exit(1)
print("[PASS] field-format-szplt: source.szplt written through TecIO, no source.tec")

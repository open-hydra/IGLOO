#!/usr/bin/env python3
"""step-pop-cells: a binary population file whose parcel names a cell outside the mesh, or lies outside the cell it
names, is refused when read (read_population: the file of another mesh).

Deck A (60 x 5 x 5 cells of 2.5 x 10 x 10 mm), the three parcels of pop.txt. `stepdrive pop` writes OUTPUT/a.bin; two
copies get one change each in the first parcel's slot (tools/step_tools.decode_pop gives its byte offset):
  index  its cell's i set to 63 (the block has 60)
  place  its x moved by one cell (2.5 mm) along x, its cell unchanged
  C0  `stepdrive run 1 1e-4 1 OUTPUT/o0.bin OUTPUT/a.bin` reads a.bin and runs (exit 0)
  C1  the same with index.bin exits 1 on "[FAIL] IGLOO: the population file OUTPUT/index.bin: parcel 1 of A names
      cell (1,63,3,3), outside its block (a file of another mesh?)"
  C2  with place.bin, exits 1 on "... parcel 1 of A lies outside the cell it names, (1,10,3,3) ..."

Usage: check.py <stepdrive>
"""
import os
import shutil
import struct
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

fails = []
drv = sys.argv[1]
st.run(drv, ["pop", "OUTPUT/a.bin", "OUTPUT/b.bin"], "pop", fails=fails)
if not fails:
    _, _, mats = st.decode_pop("OUTPUT/a.bin")
    slot = mats[0][1][0][1][0]
    print("  first parcel: ID %d, cell %s, x %.6f" % (slot["ID"], slot["i"], slot["U"][0]))
    if slot["ID"] != 1 or slot["i"] != [1, 10, 3, 3]:
        fails.append("the first parcel of a.bin is ID %d in cell %s, expected 1 in [1, 10, 3, 3]" % (slot["ID"],
                                                                                                    slot["i"]))
    raw = bytearray(open("OUTPUT/a.bin", "rb").read())
    idx = bytearray(raw)
    struct.pack_into("<i", idx, slot["off"] + 8, 63)
    open("OUTPUT/index.bin", "wb").write(idx)
    plc = bytearray(raw)
    struct.pack_into("<d", plc, slot["off"] + 68, slot["U"][0] + 0.0025)
    open("OUTPUT/place.bin", "wb").write(plc)
    want = {"a": None,
            "index": "[FAIL] IGLOO: the population file OUTPUT/index.bin: parcel 1 of A names cell (1,63,3,3), outside "
                     "its block (a file of another mesh?)",
            "place": "[FAIL] IGLOO: the population file OUTPUT/place.bin: parcel 1 of A lies outside the cell it names, "
                     "(1,10,3,3) (a file of another mesh?)"}
    for name, msg in want.items():
        rc, out, err, _ = st.run(drv, ["run", 1, 1e-4, 1, "OUTPUT/o-%s.bin" % name, "OUTPUT/%s.bin" % name], name,
                                 expect_rc=None)
        line = next((ln.strip() for ln in out.splitlines() if "[FAIL]" in ln), "")
        print("  %s.bin: exit %d %s" % (name, rc, line or "(no refusal)"))
        if msg is None:
            if rc != 0:
                fails.append("C0 the valid file a.bin was not run (exit %d): %s" % (rc, line))
        elif rc != 1 or line != msg.strip():
            fails.append("%s %s.bin: exit %d with %r, expected exit 1 with %r" % ("C1" if name == "index" else "C2",
                                                                               name, rc, line, msg))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-pop-cells: a binary population of another mesh is refused when read")

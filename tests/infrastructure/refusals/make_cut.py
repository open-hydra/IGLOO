#!/usr/bin/env python3
"""Writes the INPUT/ of the cut-overlap cases the reader refuses or accepts (tools/make_cut_case.py): four meshes of
drag-stokes's box cut by an owner block, each in full, and one spoiled copy per refusal of the reader, whose files
that equal the mesh's are links to it.

  ../cut-box-cross    G = the box, H = x in [20 dx, 30 dx] on G's grid lines (make_cut_case.py cross)
  cut-shift           H = x in [20.3 dx, 30.3 dx]: 25 groups (cell 21 merged with 20 in each column), 225 retired
                      cells (shift)
  cut-end             G = x in [0, 32 dx] ends inside H = x in [28.3 dx, 60.3 dx]: G's face 2 written 106 (end)
  cut-end3            cut-end and a third block in no pair, x in [61 dx, 65 dx] (end3)

  cut-<spoil> (on cut-shift)  stray version syntax cell-range group-pair small-alone vopen vopen-zero partner-vol
                              partner-vol-in (accepted) pairs-empty retired-gap piece-cell piece-face cell-twice
                              face-twice retired-twice weights-range weights-sum weights-scale retired-donor
                              retired-donor-cut retired-edge uncut-retired donor105 donor105-member donor105-range
                              donor105-empty weights105 mixed
  cut-<spoil> (on cut-end)    donor-edge (spoil donor106-edge), donor-face (donor106-face, accepted), inlet-covered,
                              inlet-covered-411, inlet-retired
  cut-<spoil> (on cut-end3)   donor105-nopair donor106-nopair facelet106-nopair piece-nopair

Every case: phase.txt (A 1) and properties.dat links to tests/common, as drag-stokes's.

    make_cut.py          (run from anywhere; the output is committed and a second run rewrites it byte for byte)
"""
import filecmp
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import make_cut_case as mc  # noqa: E402

MESHES = {"../cut-box-cross": "cross", "cut-shift": "shift", "cut-end": "end", "cut-end3": "end3"}
SPOILS = [("cut-shift", "cut-" + s, s) for s in (
    "stray", "version", "syntax", "cell-range", "group-pair", "small-alone", "vopen", "vopen-zero", "partner-vol",
    "partner-vol-in", "pairs-empty", "retired-gap", "piece-cell", "piece-face", "cell-twice", "face-twice",
    "retired-twice", "weights-range", "weights-sum", "weights-scale", "retired-donor", "retired-donor-cut",
    "retired-edge", "uncut-retired", "donor105", "donor105-member", "donor105-range", "donor105-empty", "weights105",
    "mixed")] + [
    ("cut-end", "cut-donor-edge", "donor106-edge"), ("cut-end", "cut-donor-face", "donor106-face"),
    ("cut-end", "cut-inlet-covered", "inlet-covered"), ("cut-end", "cut-inlet-covered-411", "inlet-covered-411"),
    ("cut-end", "cut-inlet-retired", "inlet-retired")] + [
    ("cut-end3", "cut-" + s, s) for s in ("donor105-nopair", "donor106-nopair", "facelet106-nopair", "piece-nopair")]


def fresh_input(case_dir):
    """An empty <case_dir>/INPUT with the links every case shares."""
    d = os.path.join(HERE, case_dir, "INPUT")
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    common = os.path.relpath(os.path.join(HERE, "..", "..", "common"), d)
    for f in ("phase.txt", "properties.dat"):
        os.symlink(os.path.join(common, f), os.path.join(d, f))
    return d


def main():
    for case_dir, name in MESHES.items():
        d = fresh_input(case_dir)
        mc.write(name, d)
        print(f"{os.path.normpath(case_dir)}/INPUT: {name}")
    for base, case_dir, spoil in SPOILS:
        d = fresh_input(case_dir)
        src = os.path.join(HERE, base, "INPUT")
        with tempfile.TemporaryDirectory() as t:
            mc.write(MESHES[base], t, spoil_name=spoil, gas_file=False)
            kept = []
            for f in ("bc.txt", "cut.txt"):
                if filecmp.cmp(os.path.join(t, f), os.path.join(src, f), shallow=False):
                    os.symlink(os.path.join("..", "..", base, "INPUT", f), os.path.join(d, f))
                else:
                    shutil.copyfile(os.path.join(t, f), os.path.join(d, f))
                    kept.append(f)
        os.symlink(os.path.join("..", "..", base, "INPUT", "solfile.tec"), os.path.join(d, "solfile.tec"))
        print(f"{case_dir}/INPUT: {base} spoiled by {spoil} ({', '.join(kept)})")


if __name__ == "__main__":
    main()

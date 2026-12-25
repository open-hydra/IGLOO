#!/usr/bin/env python3
"""thin-block-ord2: at gas order 2 a block one cell thick fills its ghost ring from its own cells only.

    check.py <IGLOO>

Deck: tools/make_box_case.py --nx 2 --blocks 2 (two blocks one cell thick along x, joined by a 101 face),
standard/drag-stokes's input.ini with gas-order = 2. The linear ghost fill 2 c(1) - c(2) of a face reads the second
cell from the face; in a block one cell thick that index is the ghost ring across it. The solver runs twice at
1 thread, its heap filled with 165 and with 85 at each allocation (MALLOC_PERTURB_):
  T1  both runs exit 0 and write their particle and field files; the exit record holds rows (parcels crossed)
  T2  every file of OUTPUT/ byte for byte equal between the two runs (a read of memory the solver never wrote moves
      with the fill)"""
import glob
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TESTS = os.path.join(HERE, "..", "..")


def main():
    exe = os.path.abspath(sys.argv[1])
    ini = open(os.path.join(TESTS, "standard", "drag-stokes", "input.ini")).read()
    assert ini.count("gas-order    = 1\n") == 1
    ini = ini.replace("gas-order    = 1\n", "gas-order    = 2\n")
    fails, outs = [], {}
    for fill in ("165", "85"):
        dd = os.path.join(HERE, "OUTPUT", "fill" + fill)
        shutil.rmtree(dd, ignore_errors=True)
        os.makedirs(os.path.join(dd, "OUTPUT"))
        subprocess.check_call([sys.executable, "-B", os.path.join(TESTS, "tools", "make_box_case.py"),
                               os.path.join(dd, "INPUT"), "--nx", "2", "--blocks", "2"], stdout=subprocess.DEVNULL)
        for f in ("phase.txt", "properties.dat"):
            shutil.copy(os.path.join(TESTS, "standard", "drag-stokes", "INPUT", f), os.path.join(dd, "INPUT"))
        open(os.path.join(dd, "input.ini"), "w").write(ini)
        env = dict(os.environ, OMP_NUM_THREADS="1", MALLOC_PERTURB_=fill)
        with open(os.path.join(dd, "run.out"), "w") as o:
            rc = subprocess.call([exe], cwd=dd, stdout=o, stderr=subprocess.STDOUT, env=env)
        files = sorted(os.path.basename(f) for f in glob.glob(os.path.join(dd, "OUTPUT", "*")))
        rows = [l for l in open(os.path.join(dd, "OUTPUT", "outloc-A.dat")).read().splitlines()[2:] if l.strip()] \
            if "outloc-A.dat" in files else []
        print("  T1 fill %s: exit %d, %d files, %d exit rows" % (fill, rc, len(files), len(rows)))
        if rc != 0 or not rows or "source.tec" not in files:
            fails.append("T1 fill %s: exit %d, files %s, %d exit rows" % (fill, rc, files, len(rows)))
        outs[fill] = (dd, files)
    if not fails:
        (da, fa), (db, fb) = outs["165"], outs["85"]
        differ = [f for f in fa if f not in fb or open(os.path.join(da, "OUTPUT", f), "rb").read() !=
                  open(os.path.join(db, "OUTPUT", f), "rb").read()]
        print("  T2: %d files, %d differ between the two fills %s" % (len(fa), len(differ), differ))
        if differ or fa != fb:
            fails.append("T2: %s differ between the heap fills 165 and 85" % (differ or "the file lists"))
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] thin-block-ord2: a block one cell thick at gas order 2 reads no memory it never wrote")


if __name__ == "__main__":
    main()

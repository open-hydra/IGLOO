#!/usr/bin/env python3
"""step-inj-sites: the injection sites a time-accurate run builds at set-up from the steady pinning.

Deck J: tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1 (four 401 cells on face 1, x = 0, cells 0.0375 x
0.025 x 0.025 m), NoDrag, NoHeat, `stepdrive run 3 1e-4 <steps>`; the SITE and POINT lines are written at START.
  S1  parcels-per-cell = 3: the notice ' IGLOO: time-accurate injection: 4 sites, 4 points, parcels-per-cell = 3' once
      and the steady pinning's 'Placing particles' line; sites in pinning order (m outer, n inner) with keys
      (1, 1, m, n), injection cells (1, 1, m, n), code 401, one point each at (1e-8, (m - 1/2) dy, (n - 1/2) dz) to
      1e-12 m, pending 0, last release 0, no release
  S2  fsample = 2: every second inlet cell pinned: 2 sites, (1, 1, 1, 2) and (1, 1, 2, 2)
  S3  field 1 = 0 in cell (2, 1): dropZeroFlow's notice, 3 sites, (2, 1) not among them
  S4  --families 2 (one material, two groups): 8 sites, 4 per group, the same keys in each
  S5  parcels-per-cell = 0: no notice, no 'Placing particles', no SITE line; 20 steps, every offer huge, no release
      record, the population file version 4 with the sections word 4 (no injection section)
  S6  ds = 1.0 and out-injection = on with parcels-per-cell = 3: the time-accurate notice of keys without effect lists
      neither; with parcels-per-cell = 0 it lists both
  S7  a steady run (time-accurate = false) with parcels-per-cell = 3: the notice that a steady run ignores the key,
      once, and the run ends (IGLOO_EXE)
  S8  a planar slab (--nx 4 --ny 2 --nz 1, one cell layer): 2 sites (1, 1, m, 1), one point each at
      (1e-8, (m - 1/2) dy, 0.025)
Usage: check.py <stepdrive>"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import inj_tools as it  # noqa: E402
import step_tools as st  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
BOX = ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1]
deckJ = it.make_deck(os.path.join(OUT, "deck-j"), BOX)
deckZ = it.make_deck(os.path.join(OUT, "deck-z"), BOX)
it.rewrite_inlets(deckZ, lambda m, n, p: (401, " ".join(["0.0"] + p.split()[1:])) if (m, n) == (2, 1) else (401, p))
deckF = it.make_deck(os.path.join(OUT, "deck-f2"), BOX + ["--families", 2])
STEADY_LINE = " [IGLOO] [IGLOO-BC] parcels-per-cell is read by a time-accurate run only: ignored"
UNUSED = " [IGLOO] time-accurate: keys of the steady sweep, without effect here:"


def sites_leg(tag, deck, bc, want, groups=1, drop_line=False, nz=2):
    dd = it.write_case(os.path.join(OUT, tag), deck, tag, bc=bc)
    rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 1, "OUTPUT/end.bin"], tag, fails=fails)
    if rc != 0:
        return
    n = out.count(" IGLOO: time-accurate injection: ")
    if it.notice(out) != (len(want) * groups, len(want) * groups, 3) or n != 1:
        fails.append("%s: notice %r (%d times), expected %d sites, %d points, N 3 once" %
                     (tag, it.notice(out), n, len(want) * groups, len(want) * groups))
    if "Placing particles" not in out:
        fails.append("%s: no 'Placing particles' line: the steady pinning did not run" % tag)
    if drop_line and "1 parcel(s) of inlet cells with a zero loading (field 1 = 0) not injected" not in out:
        fails.append("%s: no dropZeroFlow notice for the cell of field 1 = 0" % tag)
    d = it.parse(log)
    got = [(s["g"], s["s"], tuple(s["key"]), tuple(s["cell"]), s["code"], s["P"], s["pending"], s["tLast"],
            s["nReleased"]) for s in d["SITE"]]
    exp = [(g, k + 1, (1, 1, m, n), (1, 1, m, n), 401, 1, 0.0, 0.0, 0) for g in range(1, groups + 1)
           for k, (m, n) in enumerate(want)]
    if got != exp:
        fails.append("%s: SITE lines %r, expected %r" % (tag, got, exp))
    for g in range(1, groups + 1):
        for k, (m, n) in enumerate(want):
            pts = d["POINT"].get((1, g, k + 1), [])
            ref = it.point(m, n, 2, nz)
            if len(pts) != 1 or max(abs(a - b) for a, b in zip(pts[0], ref)) > 1e-12:
                fails.append("%s: group %d site %d points %r, expected [%r]" % (tag, g, k + 1, pts, ref))
    print("  %s: %d sites %s" % (tag, len(d["SITE"]), [tuple(s["key"]) for s in d["SITE"]]))


ALL = it.site_order(2, 2)
sites_leg("s1", deckJ, "parcels-per-cell = 3", ALL)
sites_leg("s2", deckJ, "parcels-per-cell = 3\nfsample = 2", [(1, 2), (2, 2)])
sites_leg("s3", deckZ, "parcels-per-cell = 3", [(1, 1), (1, 2), (2, 2)], drop_line=True)
sites_leg("s4", deckF, "parcels-per-cell = 3", ALL, groups=2)
deckS = it.make_deck(os.path.join(OUT, "deck-slab"), ["--nx", 4, "--ny", 2, "--nz", 1, "--kv", 1, "--kt", 1])
sites_leg("s8", deckS, "parcels-per-cell = 3", it.site_order(2, 1), nz=1)

# S5: N = 0
dd = it.write_case(os.path.join(OUT, "s5"), deckJ, "s5", bc="parcels-per-cell = 0")
rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 20, "OUTPUT/end.bin"], "s5", fails=fails)
if rc == 0:
    d = it.parse(log)
    if it.notice(out) is not None or "Placing particles" in out or d["SITE"]:
        fails.append("S5: N = 0 printed the notice, pinned or wrote SITE lines")
    if len(d["STEP"]) != 20 or any(v[1] < 1e300 for v in d["STEP"].values()):
        fails.append("S5: offers %r, expected 20 huge ones" % sorted(v[1] for v in d["STEP"].values())[:3])
    if os.path.exists(os.path.join(dd, "OUTPUT", "injection-A.bin")):
        fails.append("S5: a release record was written")
    end = os.path.join(dd, "OUTPUT", "end.bin")
    if not os.path.isfile(end) or st.decode_pop(end)[0] != 4 or open(end, "rb").read(28)[24:] != b"\x04\0\0\0":
        fails.append("S5: the population file is missing or not version 4 with the sections word 4 (no sites)")

# S6: the notice of keys without effect
for tag, n, listed in (("s6-n3", 3, False), ("s6-n0", 0, True)):
    dd = it.write_case(os.path.join(OUT, tag), deckJ, tag, bc="parcels-per-cell = %d\nds = 1.0" % n,
                       io="out-injection = on")
    rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 1, "OUTPUT/end.bin"], tag, fails=fails)
    words = " ".join(ln[len(UNUSED):] for ln in out.splitlines() if ln.startswith(UNUSED)).split()
    for key in ("ds", "out-injection"):
        if rc == 0 and (key in words) != listed:
            fails.append("%s: the notice of keys without effect %r %s %s" % (tag, words, "lacks" if listed else "lists",
                                                                            key))

# S7: a steady run ignores the key with a notice
dd = it.write_case(os.path.join(OUT, "s7"), deckJ, "s7", bc="parcels-per-cell = 3", ta="false")
p = subprocess.run([os.environ["IGLOO_EXE"]], cwd=dd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                   env=dict(os.environ, OMP_NUM_THREADS="1"))
out = p.stdout.decode(errors="replace")
open(os.path.join(dd, "OUTPUT", "steady.out"), "w").write(out)
if p.returncode != 0 or out.count(STEADY_LINE) != 1:
    fails.append("S7: steady run rc %d, the notice %d times (expected rc 0, once)" % (p.returncode,
                                                                                   out.count(STEADY_LINE)))

it.finish(fails, "step-inj-sites", "the sites are the steady pinning's points, one per face cell and group")

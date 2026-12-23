#!/usr/bin/env python3
"""step-inj-refuse: the set-up refusals of time-accurate injection and the run without injection, through stepdrive.

Deck J (tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1) and its variants; each refusal: exit code
IGLOO_ERROR_STOP_RC, the text in stderr, no 'Placing particles' in stdout.
  F1  the outlet face coded 405 (no inlet payload), parcels-per-cell = 1: refused, the code named
  F2  the same deck, parcels-per-cell = 0: 5 steps, no pinning, no notice
  F3  every inlet cell of field 1 = 0, no parcels-per-cell: refused (the key is required whatever the loading)
  F4  parcels-per-cell = -1, = 2.0 and = 1000000000 (10 digits): refused while input.ini is read; = 999999999, the
      largest accepted: one step, the setup notice '4 sites, 4 points, parcels-per-cell = 999999999'
  F5  parcels-per-cell = - (the registry's default, not set) on deck J: F3's refusal of the absent key
  F6  deck J with the radius (field 6) of cell (2, 1) 0, Dirac law, N = 3: refused at set-up, the face cell, the
      family and the radius named, no step taken (the pinning runs first)
  F7  the same with cell (1, 2) of radius -1e-6 m
Usage: check.py <stepdrive>"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import inj_tools as it  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
BOX = ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1]
deckJ = it.make_deck(os.path.join(OUT, "deck-j"), BOX)
deck405 = it.make_deck(os.path.join(OUT, "deck-405"), BOX + ["--outlet-code", 405])
deck0 = it.make_deck(os.path.join(OUT, "deck-0"), BOX)
it.rewrite_inlets(deck0, lambda m, n, p: (401, " ".join(["0.0"] + p.split()[1:])))
CODE = ("IGLOO: [IGLOO-Numerics] time-accurate = true injects through codes 401-403, 411 and 413 only: the bc file "
        "holds code 405 (no inlet payload)")
NEED = ("IGLOO: [IGLOO-Numerics] time-accurate = true with inlet faces needs [IGLOO-BC] parcels-per-cell "
        "(0 = no injection)")
WORD = "IGLOO: [IGLOO-BC] parcels-per-cell must be an integer from 0 to 999999999"


def refused(tag, deck, bc, text):
    dd = it.write_case(os.path.join(OUT, tag), deck, tag, bc=bc)
    rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 1, "OUTPUT/end.bin"], tag, expect_rc=None)
    if rc != it.STOP_RC or text not in err or "Placing particles" in out:
        fails.append("%s: rc %d (expected %d), text %s in stderr, 'Placing particles' %s" %
                     (tag, rc, it.STOP_RC, "found" if text in err else "NOT found",
                      "printed" if "Placing particles" in out else "absent"))
    else:
        print("  %s: refused: %s" % (tag, text))


refused("f1", deck405, "parcels-per-cell = 1", CODE)
dd = it.write_case(os.path.join(OUT, "f2"), deck405, "f2", bc="parcels-per-cell = 0")
rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 5, "OUTPUT/end.bin"], "f2", fails=fails)
if rc == 0 and ("Placing particles" in out or it.notice(out) is not None or len(it.parse(log)["STEP"]) != 5):
    fails.append("f2: N = 0 on a deck with code 405 pinned, printed the notice or did not take 5 steps")
refused("f3", deck0, "", NEED)
refused("f4-neg", deckJ, "parcels-per-cell = -1", WORD)
refused("f4-real", deckJ, "parcels-per-cell = 2.0", WORD)
refused("f4-big", deckJ, "parcels-per-cell = 1000000000", WORD)
dd = it.write_case(os.path.join(OUT, "f4-max"), deckJ, "f4-max", bc="parcels-per-cell = 999999999")
rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 1, "OUTPUT/end.bin"], "f4-max", fails=fails)
if rc == 0 and (it.notice(out) != (4, 4, 999999999) or len(it.parse(log)["STEP"]) != 1):
    fails.append("f4-max: N = 999999999 gave the notice %r and %d steps (expected (4, 4, 999999999), 1)" %
                 (it.notice(out), len(it.parse(log)["STEP"])))
refused("f5-dash", deckJ, "parcels-per-cell = -", NEED)


def no_diameter(tag, cell, fields, text):
    """A deck J whose inlet cell `cell` carries `fields` (index: value of the payload): refused at set-up with `text`,
    no STEP line (the steady pinning prints 'Placing particles' first)."""
    deck = it.make_deck(os.path.join(OUT, "deck-" + tag), BOX)

    def fn(m, n, p):
        w = p.split()
        if (m, n) == cell:
            for k, v in fields.items():
                w[k] = v
        return 401, " ".join(w)
    it.rewrite_inlets(deck, fn)
    dd = it.write_case(os.path.join(OUT, tag), deck, tag, bc="parcels-per-cell = 3")
    rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 30, "OUTPUT/end.bin"], tag, expect_rc=None)
    steps = len(it.parse(log)["STEP"])
    if rc != it.STOP_RC or text not in err or steps != 0:
        fails.append("%s: rc %d (expected %d), text %s in stderr, %d steps taken (expected 0); stderr %r" %
                     (tag, rc, it.STOP_RC, "found" if text in err else "NOT found", steps, err.strip()[-160:]))
    else:
        print("  %s: refused at set-up: %s" % (tag, text))


DIAM = "IGLOO: time-accurate injection: face cell (1,1,%d,%d), family 1: its size law gives no positive diameter " \
       "(field 6, the radius, is %s)"
no_diameter("f6-zero", (2, 1), {5: "0.0"}, DIAM % (2, 1, "0.0000E+00"))
no_diameter("f7-neg", (1, 2), {5: "-1.0E-06"}, DIAM % (1, 2, "-1.0000E-06"))

it.finish(fails, "step-inj-refuse", "the injection refusals at set-up, and a deck with code 405 without injection")

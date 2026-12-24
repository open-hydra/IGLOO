#!/usr/bin/env python3
"""step-inj-ownborn: the own-born count of a site: a parcel of the population file inside the injection cell is not
one of its own, and its own parcels still in the cell hold its releases back.

Deck: tools/make_box_case.py --nx 4 --ny 2 --nz 2 --ug 0 --kv 1 --kt 1, face-1 cell (1, 1) rewritten 402 (gp 0.5
kg/s/m^2, |v| 10 m/s along the inward normal, Tp 600 K, the deck's Dirac radius: tools/inj_tools.to402), the other
three 400; gas at rest, NoHeat; population pop.txt: one parcel at rest at (0.02, 0.01, 0.015), inside the injection
cell (1, 1, 1); N = 1, dt = 1e-4, 600 steps.
  H1 NoDrag, `stepdrive run 1 1e-4 600`: releases every 19 steps from step 20 (cadence (0.0375 - 1e-8)/10/2 =
     1.875e-3 s): 31 rows, clock (s - 1) dt, IDs 2 to 32 (the population parcel is ID 1), M = 19 dt gp area (1e-12),
     U V W = (10, 0, 0)
  H2 the population parcel still at (0.02, 0.01, 0.015) at the end (PARCEL line of ID 1)
  H3 Stokes drag, `stepdrive run 3 1e-4 600`: a released parcel stops at eps + 10 tau_p = 1.287e-2 m, inside the
     injection cell, so the count binds: IDs 2 and 3 at steps 20 and 39 (clock 19 dt, 38 dt), then none; M = 19 dt gp
     area each, the pending mass at the end 562 dt gp area (1e-12)
  H4 the IDs' limit: H1's deck run 1 step to seed.bin (version 4), its group's lastID (the int64 after the material's
     name and group count) and ID base (the int64 after the IGLOOINJ magic and the material's totals) set to
     2^63 - 2, then `stepdrive run 1 1e-4 60` from it: the release takes ID 2^63 - 1 = 9223372036854775807 (the
     base + site 1 + 1 x 0), the largest 64-bit integer, and the next offer that would number a release stops the run
     (exit code IGLOO_ERROR_STOP_RC, the text naming the material, the group and the limit)
Usage: check.py <stepdrive>"""
import os
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import inj_tools as it  # noqa: E402
import step_tools as st  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
deck = it.make_deck(os.path.join(OUT, "deck"), ["--nx", 4, "--ny", 2, "--nz", 2, "--ug", 0, "--kv", 1, "--kt", 1])
it.rewrite_inlets(deck, it.to402)
POP = "material x y z u v w T d N\nA 0.02 0.01 0.015 0.0 0.0 0.0 600.0 1.189e-5 100.0\n"
RATE = 0.5 * 0.025 * 0.025


def case(tag, drag):
    dd = it.write_case(os.path.join(OUT, tag), deck, "own-born, " + drag, drag=drag, bc="parcels-per-cell = 1",
                       pop="population = pop.txt")
    open(os.path.join(dd, "pop.txt"), "w").write(POP)
    return dd


dd = case("h1", "NoDrag")
rc, out, err, log = it.leg(drv, dd, ["run", 1, 1e-4, 600, "OUTPUT/end.bin"], "h1", threads=1, fails=fails)
if rc == 0:
    want, _ = it.release_train(4, [(1, 1)], 1, [1e-4] * 600, RATE, fixed_in_cell=1)
    got = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
    steps = [w["step"] for w in want]
    print("  h1: %d release rows, %d expected, steps %s ..." % (len(got), len(want), steps[:3]))
    if len(want) != 31 or steps[0] != 20 or set(b - a for a, b in zip(steps, steps[1:])) != {19}:
        fails.append("H1: the oracle's train %r" % steps[:4])
    if (len(got) != len(want) or any(r["ID"] != w["ID"] or it.rel(r["time"], w["t"]) > 1e-12 or
                                     it.rel(r["M"], w["M"]) > 1e-12 or abs(r["U"] - 10.0) > 1e-11 or
                                     abs(r["V"]) > 1e-11 or abs(r["W"]) > 1e-11 for r, w in zip(got, want))):
        fails.append("H1: release rows %r, expected %r" % ([(r["ID"], r["time"], r["M"]) for r in got[:3]],
                                                           [(w["ID"], w["t"], w["M"]) for w in want[:3]]))
    par = [p for p in st.parse_log(log)["PARCEL"] if p.get("ID") == 1]
    if len(par) != 1 or max(abs(a - b) for a, b in zip(par[0]["x"], (0.02, 0.01, 0.015))) > 1e-12:
        fails.append("H2: the population parcel %r" % par)

dd = case("h3", "Stokes")
rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 600, "OUTPUT/end.bin"], "h3", threads=1, fails=fails)
if rc == 0:
    got = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
    inj = it.parse(log)["INJ"].get(600)
    print("  h3: releases %r, pending at the end %r" % ([(r["ID"], r["time"]) for r in got], inj and inj[5]))
    if ([(r["ID"], round(r["time"] / 1e-4)) for r in got] != [(2, 19), (3, 38)]
            or any(it.rel(r["M"], 19 * 1e-4 * RATE) > 1e-12 for r in got)
            or inj is None or it.rel(inj[5], 562 * 1e-4 * RATE) > 1e-12):
        fails.append("H3: releases %r, pending %r; expected IDs 2, 3 at 19 dt and 38 dt, M = 19 dt rate each, "
                     "pending 562 dt rate" % ([(r["ID"], r["time"], r["M"]) for r in got], inj and inj[5]))

dd = case("h4", "NoDrag")
TOP = 2 ** 63 - 1
WRAP = ("IGLOO: time-accurate injection: material A group 1 has released parcel IDs up to the largest one, "
        "9223372036854775807 (parcel IDs are 64-bit integers)")
if it.leg(drv, dd, ["run", 1, 1e-4, 1, "OUTPUT/seed.bin"], "h4-seed", threads=1, fails=fails)[0] == 0:
    seed = os.path.join(dd, "OUTPUT", "seed.bin")
    raw = bytearray(open(seed, "rb").read()) if os.path.isfile(seed) else bytearray()
    # magic, version, time, nmat, parts, name length, 'A', ngroups; then lastID int64, nslot; the slots (148 bytes);
    # IGLOOINJ, the material's five totals, then the group's ID base
    at = 8 + 4 + 8 + 4 + 4 + 4 + 1 + 4
    ok = len(raw) >= at + 12 and raw[:8] == b"IGLOOPOP" and struct.unpack_from("<i", raw, 8)[0] == 4
    if ok:
        last, nslot = struct.unpack_from("<qi", raw, at)
        bat = at + 12 + 148 * nslot + 8 + 40
        ok = (last == 1 and len(raw) >= bat + 8 and raw[bat - 48:bat - 40] == b"IGLOOINJ"
              and struct.unpack_from("<q", raw, bat)[0] == 1)
    if not ok:
        fails.append("H4: seed.bin is not a version-4 population file of material A with lastID 1 and ID base 1")
    else:
        struct.pack_into("<q", raw, at, TOP - 1)
        struct.pack_into("<q", raw, bat, TOP - 1)
        open(os.path.join(dd, "OUTPUT", "seed-wrap.bin"), "wb").write(bytes(raw))
        rc, out, err, log = it.leg(drv, dd, ["run", 1, 1e-4, 60, "OUTPUT/end.bin", "OUTPUT/seed-wrap.bin"], "h4",
                                   threads=1, expect_rc=None)
        ids = [r["ID"] for r in it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))]
        print("  h4: rc %d, release IDs %r, %d steps" % (rc, ids, len(it.parse(log)["STEP"])))
        if rc != it.STOP_RC or WRAP not in err or ids != [TOP]:
            fails.append("H4: rc %d (expected %d), the limit's text %s in stderr, release IDs %r (expected "
                         "[9223372036854775807])" % (rc, it.STOP_RC, "found" if WRAP in err else "NOT found", ids))

it.finish(fails, "step-inj-ownborn", "a population parcel does not hold the site back, its own parcels do")

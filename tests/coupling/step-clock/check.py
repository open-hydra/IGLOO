#!/usr/bin/env python3
"""step-clock: the run's clock (set_time, run_time) and the parcels' simulation time.

Deck E1 and step-events-e1's three ballistic parcels (one leaves through x = 0.15 at step 6), 2 stages, dt = 1e-4,
every run at one thread. t0 = 0.37 s.
  A  `run 2 1e-4 10 full.bin - 0.37`: run_time (each STEP line's t) = t0 + s dt (1e-14); every live parcel's time =
     run_time, the same bits; the exit row of parcel 3 holds the time of step 6 (its text precision, 1e-8); full.bin's
     time = run_time
  B  `run 2 1e-4 5 half.bin - 0.37`, then `run 2 1e-4 5 cont.bin half.bin` (no set_time: the clock is the file's):
     cont.bin == full.bin and the exit file == A's, byte for byte
  C  `run 2 1e-4 5 cont2.bin half.bin <half's time as printed>`: set_time agreeing with the file is taken, the clock
     stays the file's: cont2.bin == full.bin
  D  half.bin named by [IGLOO-Parameters] population (OUTPUT/key): the clock starts at the file's time; 5 steps:
     every parcel's time = run_time; k.bin == full.bin
  R  the refusals, each a stop with its message and no return: set_time(-1); set_time after a step; set_time off a
     binary file's time; a binary file read after set_time, off its time; write_population at a time other than the
     clock

Usage: check.py <stepdrive>
"""
import os
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
import step_tools as st

T0, DT = 0.37, 1.0e-4
STOP_RC = int(os.environ.get("IGLOO_ERROR_STOP_RC", "128"))
REFUSE = {"negative": "IGLOO: set_time: the time must be finite and >= 0",
          "late": "IGLOO: set_time: a step has begun (the clock advances with the steps)",
          "binary": "s is not the binary population's time",
          "setbin": "s is not set_time's",
          "write": "s is not the run's clock"}
fails = []
drv = os.path.abspath(sys.argv[1])


def same_bytes(a, b, what):
    if open(a, "rb").read() != open(b, "rb").read():
        fails.append("%s: %s and %s differ" % (what, a, b))


def clock_checks(log, tag, nsteps, t_start):
    """STEP t = t_start + s dt; every live parcel's time = the last STEP's t, the same bits. Returns the STEP times."""
    lg = st.parse_log(log)
    ts = [row[0] for _, row in lg["STEP"]]
    want = t_start
    for s, t in enumerate(ts, 1):
        want += DT
        if st.rel(t, want) > 1e-14:
            fails.append("%s: run_time after step %d is %.17e, expected %.17e" % (tag, s, t, want))
    if len(ts) != nsteps:
        fails.append("%s: %d steps logged" % (tag, len(ts)))
        return ts
    bad = [(p["ID"], p["age"]) for p in lg["PARCEL"] if p["age"] != ts[-1]]
    print("  %s: run_time %.17e after %d steps, %d live parcels at it" % (tag, ts[-1], nsteps,
                                                                       len(lg["PARCEL"]) - len(bad)))
    if bad or not lg["PARCEL"]:
        fails.append("%s: parcel times %r, not run_time %.17e" % (tag, bad, ts[-1]))
    return ts


# A
rc, _, _, log = st.run(drv, ["run", 2, DT, 10, "OUTPUT/full.bin", "-", T0], "full", threads=1, fails=fails)
if rc == 0:
    shutil.copy("OUTPUT/outloc-A.dat", "OUTPUT/full-outloc-A.dat")
    ts = clock_checks(log, "A", 10, T0)
    rows = [ln.split() for ln in open("OUTPUT/outloc-A.dat").read().splitlines()[2:] if ln.strip()]
    print("  A: exit rows (ID, time, bc) %r" % [(int(r[8]), float(r[9]), int(r[10])) for r in rows])
    if len(ts) == 10 and (len(rows) != 1 or int(rows[0][8]) != 3 or int(rows[0][10]) != 400
                          or st.rel(float(rows[0][9]), ts[5]) > 1e-8):
        fails.append("A: exit rows %r, expected parcel 3 at time %.9e (step 6), bc 400" % (rows, ts[5]))
    t_file = st.decode_pop("OUTPUT/full.bin")[1]
    if len(ts) == 10 and t_file != ts[-1]:
        fails.append("A: full.bin's time %.17e, run_time %.17e" % (t_file, ts[-1]))

# B
rc, _, _, log = st.run(drv, ["run", 2, DT, 5, "OUTPUT/half.bin", "-", T0], "half", threads=1, fails=fails)
t_half = None
if rc == 0:
    t_half = clock_checks(log, "B half", 5, T0)[-1]
    rc, _, _, log = st.run(drv, ["run", 2, DT, 5, "OUTPUT/cont.bin", "OUTPUT/half.bin"], "cont", threads=1,
                           fails=fails)
    if rc == 0:
        clock_checks(log, "B cont", 5, t_half)
        same_bytes("OUTPUT/full.bin", "OUTPUT/cont.bin", "B")
        same_bytes("OUTPUT/full-outloc-A.dat", "OUTPUT/outloc-A.dat", "B exit file")

# C
if t_half is not None:
    rc, _, _, log = st.run(drv, ["run", 2, DT, 5, "OUTPUT/cont2.bin", "OUTPUT/half.bin", "%.16e" % t_half], "cont2",
                           threads=1, fails=fails)
    if rc == 0:
        same_bytes("OUTPUT/full.bin", "OUTPUT/cont2.bin", "C")

# D
if t_half is not None:
    os.makedirs("OUTPUT/key/OUTPUT", exist_ok=True)
    ini = open("input.ini").read()
    assert ini.count("population  = pop.txt") == 1
    open("OUTPUT/key/input.ini", "w").write(ini.replace("population  = pop.txt", "population  = ../half.bin"))
    if not os.path.lexists("OUTPUT/key/INPUT"):
        os.symlink(os.path.join("..", "..", "INPUT"), "OUTPUT/key/INPUT")
    here = os.getcwd()
    os.chdir("OUTPUT/key")
    rc, _, _, log = st.run(drv, ["run", 2, DT, 5, "OUTPUT/k.bin"], "key", threads=1, fails=fails)
    if rc == 0:
        clock_checks(log, "D", 5, t_half)
        same_bytes(os.path.join(here, "OUTPUT/full.bin"), "OUTPUT/k.bin", "D")
    os.chdir(here)

# R
for what, payload in REFUSE.items():
    args = ["clockref", what] + (["OUTPUT/half.bin"] if what in ("binary", "setbin") else [])
    rc, out, err, log = st.run(drv, args, "ref-" + what, threads=1, expect_rc=None)
    returned = any(ln.startswith("RETURNED") for ln in log)
    print("  R %s: exit %d, %s" % (what, rc, (err.strip().splitlines() or ["(no stderr)"])[-1][:110]))
    if rc != STOP_RC or payload not in err or returned:
        fails.append("R %s: exit %d (expected %d), payload %r in stderr: %s, returned: %s"
                     % (what, rc, STOP_RC, payload, payload in err, returned))

if fails:
    for f in fails:
        print("[FAIL] " + f)
    sys.exit(1)
print("[PASS] step-clock: the parcels carry the run's clock from set_time, a restart and the population key")

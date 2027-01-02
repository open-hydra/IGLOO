#!/usr/bin/env python3
"""step-atomic: a time-accurate run's whole files when one cannot be written, and written in place (stepdrive).

Deck: step-snapshot's (erosion/wall-flux's box, A in two groups and B in one, its 15 parcels, three more of A that
leave at the second step and two of A at rest, pop.txt; no drag, no heat). OUT runs 10 steps of 1e-4 s with 1 stage and an output after the 5th (tag -1) and at the end (untagged): each
output the source grid file, the snapshots (snapshot-<mat><tag>.dat, written under a temporary name) and the
population (popout<tag>.bin, write_population without a status, in place), end.bin after the last; the exit records
(outloc-<mat>.dat) are appended at every step, in place. Each leg in OUTPUT/<leg>/ at one thread:
  T1 ref      exit 0, every file, no temporary file (<stem>.part.<ext>) left, no warning
  T2 open     a directory at the temporary names of snapshot-A-1.dat and source-1.tec, a previous snapshot-A-1.dat:
              exit 0, the warning '[WARNING] OUTPUT/<file> was not written (status N)', N > 0, once for each of
              the two, snapshot-A-1.dat the previous file, no source-1.tec, the other files T1's byte for byte
  T3 inplace  atomic-output = false with T2's directories: no warning, every file T1's (the directories never
              opened, still empty)
  T4 full     the files limited to one byte less than T1's outloc-A.dat (RLIMIT_FSIZE, SIGXFSZ blocked: the disk full
              past it), refused under 1024 bytes (KMP_MIN): each file of T1 at most that size T1's; a larger snapshot
              (snapshot-A-1), grid or population file absent with one warning; each exit record the one T1's sizes
              after each step give (tools/step_tools.record_under: a step whose rows do not fit leaves none), its
              header and whole rows, per failed step one warning that it was not written and one that its rows were
              dropped (cut back to the bytes before it, or the file it began removed); no temporary file left
  T5 status   stepdrive popstat (write_population with a status, a coupler's call) to OUTPUT/p.part.bin: POPSTAT 0,
              the file there, no warning; to OUTPUT/q.bin, a directory: POPSTAT > 0, no warning, still a
              directory; to OUTPUT/r.bin with T4's limit, smaller than p.part.bin: POPSTAT > 0, no warning, no
              OUTPUT/r.bin
  T6 v4       popstat on a deck with injection sites (tools/make_box_case.py --nx 4 --ny 2 --nz 2, four 401 cells,
              parcels-per-cell = 3, 20 parcels of A in pop4.txt): the population file is version 4 (64-bit IDs, the
              sites); to OUTPUT/p4.part.bin POPSTAT 0, the version word 4, the file larger than 1024 bytes plus a slot;
              to OUTPUT/r4.bin limited to 1024 bytes (the limit inside its slots): POPSTAT > 0, no warning, no file
  T7 exit     T6's deck, out for 2 steps of 2e-3 s (`out 1 2e-3 2 2 number 0 0 0 OUTPUT/end.bin`; an exit at the
              first step, exits and releases at the second), against the same run of 1 step and of 2: a previous
              outloc-A.bin made read-only, its write permission given back after step 1 (stepdrive --after-step):
              exit 0, the warning for outloc-A.bin once, outloc-A.bin begun again at step 2 (the 2-step run's header
              and its rows after the 1-step run's), never appended to the previous file; injection-A.bin, on its own
              state, the 2-step run's byte for byte
  T8 release  T7 with the previous file at injection-A.bin: injection-A.bin begun again at step 2, outloc-A.bin
              (begun at step 1) the 2-step run's byte for byte
  T9 places   T4's rule at limits placed in each file of T1 (at half of it, 600 bytes and one byte before its end; each
              limit of at least KMP_MIN bytes, once, T4's aside), and T5's and T6's failed popstat at limits placed in
              p.part.bin and p4.part.bin: a run-time library's buffer (128 KiB for gfortran's unformatted units) loses a
              cut late in a file at the close, an early one at a write
  T10 later   stepdrive --fsize a L (the driver's own soft limit for the steps from a on, back after each step): a step
              a of T1's exit record with more rows than a later step b, L its size before step a plus step b's rows:
              step a fails and a later step appends; then step a alone limited one byte past its size before it: the
              record T1's without step a's rows
  T11 device  outloc-A.dat a link to /dev/full for step j (put back after it): the step's cut-back fails, one warning;
              every save after it records the length unknown (-2) with its warning, the file put back appended to
  T11b anew   T11's link removed after step j: popout-1.bin (after the removal) records the lost record -2 with
              the save's warning; the record begun anew, end.bin records its length again
  T11c wo     T11 with the file put back write-only: every later save -2 with the reason of the failed cut-back (no
              file looked at: a sync would fail on it)
  T11d twice  T11, then a later step with rows limited one byte past the record's size: cut back, the record still
              lost: every save after it -2
  T12 cut     stepdrive truncate (IGLOO_records rec_truncate): a file cut, a length below 0 (-2), a directory, a device
              and a missing path (-1)
  T13 bounds  deck D (four sites, a release at each at every step, four exits a step from step 11), text and binary,
              both records, limits from the first step at a header's end, one byte inside and past it, one byte inside
              the first row of the first, a middle and the last step with rows, a step's end, a row's end inside a
              step, the file's end: each record record_under's
  T14 begin   deck D's records limited at step 1 to one byte inside the smaller header (each begins with its header
              alone there): no file after step 1 (the driver's --after-step test), both the one-go files; the release
              record removed after step 4 and step 5 (which begins it with rows) limited one byte past its header:
              no file after step 5, the record the one-go header and the rows of steps 6-14
  T16 link    deck D's release record a link to a file not yet there for step 5, limited: the link kept, its
              target emptied, the record begun through it at step 6; a link to /dev/full at the exit record: kept, not
              emptied, every step fails, no record
  T17 dir     a first write over a file in a directory without write permission: its removal refused, emptied, the
              record begun at the next step
  T15 ro      outloc-A.dat read-only for step j: the open fails (for writing only), no cut-back, the record intact
              and appended to after, popout-1.bin at step j records its size before the step

Usage: check.py <stepdrive>
"""
import os
import re
import resource
import shutil
import signal
import subprocess
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import inj_tools as it  # noqa: E402
import step_tools as stt  # noqa: E402
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import igloo_particles as ipf  # noqa: E402
OUT = ["out", 1, 1.0e-4, 10, 5, "number", 1, 0, 0, "OUTPUT/end.bin"]
NSTEP = 10
WARN = re.compile(r"^ \[WARNING\] OUTPUT/(\S+) was not written \(status (-?\d+)\)$", re.M)
# a failed step's rows dropped: the record cut back, the file it began removed, or a cut-back that failed
CUT, GONE, LOST, SAVE_LOST = stt.DROPPED, stt.REMOVED, stt.UNCUT, stt.SAVE_UNCUT
# the file a failed first write began emptied and kept (a link; a removal refused), kept and not emptied (a device)
EMPTIED, KEPT = stt.EMPTIED, stt.KEPT
NCOL = {"outloc-": 12, "injection-": 13}
# deck D (tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1, step-record-cut's): a release at each of its four
# sites at every step, four exits at every step from step 11
DT_D, N_D = 1.37e-3, 14
PART = re.compile(r"(\.part\.[^./]+|\.part)$")
APPENDED = ("outloc-", "injection-")
# The smallest file-size limit a run may be given: under 1024 bytes the Intel OpenMP runtime cannot size its 1024-byte
# registration file /dev/shm/__KMP_REGISTERED_LIB_<pid>_<uid> and leaves it empty, and a later program of the same
# user given that PID dies on it (SIGBUS), also after this test is killed
KMP_MIN = 1024
FULL = "/dev/full"
# the legs skipped as root (the final line names them)
SKIPPED = []


def leg_dir(name, key):
    """OUTPUT/<name>/: INPUT/ and pop.txt symlinked, input.ini with key in [IGLOO-IO] (none: as it is)."""
    d = os.path.join(HERE, "OUTPUT", name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, "OUTPUT"))
    for f in ("INPUT", "pop.txt"):
        os.symlink(os.path.realpath(os.path.join(HERE, f)), os.path.join(d, f))
    ini = open(os.path.join(HERE, "input.ini")).read()
    assert ini.count("[IGLOO-IO]\n") == 1
    if key:
        ini = ini.replace("[IGLOO-IO]\n", "[IGLOO-IO]\n" + key + "\n", 1)
    open(os.path.join(d, "input.ini"), "w").write(ini)
    return d


def run(drv, d, args, fsize=None):
    """The driver in d at one thread; (exit code, stdout, step log). fsize: the largest file it may write."""
    def limits():
        try:
            soft, hard = resource.getrlimit(resource.RLIMIT_STACK)
            resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))
        except (ValueError, OSError):
            pass
        if fsize is not None:
            # blocked, not ignored: libgfortran installs its own SIGXFSZ handler at start-up, over an ignored signal,
            # and the program dies of it; a blocked signal stays blocked across exec and the write fails with EFBIG
            signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGXFSZ})
            resource.setrlimit(resource.RLIMIT_FSIZE, (fsize, fsize))
    if fsize is not None and fsize < KMP_MIN:
        report(["a file-size limit of %d bytes, under %d: the OpenMP runtime would leave an empty registration file "
                "in /dev/shm that kills a later program given the driver's PID" % (fsize, KMP_MIN)])
    env = dict(os.environ, OMP_NUM_THREADS="1", KMP_STACKSIZE="100M")
    p = subprocess.run([drv] + [str(a) for a in args], cwd=d, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       preexec_fn=limits)
    out = p.stdout.decode(errors="replace")
    open(os.path.join(d, "run_out.txt"), "w").write(out)
    open(os.path.join(d, "run_err.txt"), "wb").write(p.stderr)
    log = os.path.join(d, "OUTPUT", "step-log.txt")
    return p.returncode, out, (open(log).read() if os.path.isfile(log) else "")


def files(d):
    """The regular files of d/OUTPUT, the driver's step log aside."""
    o = os.path.join(d, "OUTPUT")
    return sorted(f for f in os.listdir(o) if os.path.isfile(os.path.join(o, f)) and f != "step-log.txt")


def read(d, f):
    """The bytes of d/OUTPUT/f; None when it is not a file."""
    p = os.path.join(d, "OUTPUT", f)
    if not os.path.isfile(p):
        return None
    with open(p, "rb") as fh:
        return fh.read()


def parts(d):
    return sorted(f for f in os.listdir(os.path.join(d, "OUTPUT")) if PART.search(f))


def nbytes(b):
    return "no file" if b is None else "%d bytes" % len(b)


def appended(check, tag, d, out, refs, sizes, limits):
    """Each record of the steps in d/OUTPUT after a run whose step k could write files of up to limits[k - 1] bytes
    (None: no limit), against the one-go run's bytes refs[f] and its sizes after each step (tools/step_tools
    record_under: a failed step leaves no row of it): the bytes, a header and whole rows (binary: igloo_particles
    reads it), per failed step one warning that it was not written and one that its rows were dropped (the bytes the
    record was cut back to, or the file removed); no cut-back that failed. {file: [(step, bytes before it)]}."""
    warned = [w[0] for w in WARN.findall(out)]
    cut, gone = CUT.findall(out), GONE.findall(out)
    check(not LOST.findall(out), "%s: a cut-back that failed: %s" % (tag, LOST.findall(out)))
    got_failed = {}
    for f in sorted(refs):
        head, rows = stt.record_steps(refs[f], sizes[f])
        want, failed = stt.record_under(head, rows, limits, release=f.startswith("injection-"))
        got_failed[f] = failed
        got = read(d, f)
        check(got == want, "%s: OUTPUT/%s holds %s, expected %s (the one-go file without the rows of the steps "
              "that do not fit: %s)" % (tag, f, nbytes(got), nbytes(want), failed))
        if got is not None:
            if got[:8] == b"IGLOOPRT":
                try:
                    ipf.read(os.path.join(d, "OUTPUT", f))
                    whole = True
                except ValueError:
                    whole = False
            else:
                whole = stt.record_whole(got, next(n for k, n in NCOL.items() if f.startswith(k)))
            check(whole, "%s: OUTPUT/%s is not its header and whole rows" % (tag, f))
        check(warned.count(f) == len(failed), "%s: OUTPUT/%s: %d warning(s) 'was not written', %d step(s) failed"
              % (tag, f, warned.count(f), len(failed)))
        held = [h for _, h in failed if h is not None]
        check([int(n) for g, n in cut if g == f] == held, "%s: OUTPUT/%s cut back to %s bytes, expected %s"
              % (tag, f, [int(n) for g, n in cut if g == f], held))
        check(gone.count(f) == len(failed) - len(held), "%s: OUTPUT/%s removed %d time(s), expected %d"
              % (tag, f, gone.count(f), len(failed) - len(held)))
    print("  %s: %s" % (tag, "; ".join("%s %s, failed (step, bytes before) %s" % (f, nbytes(read(d, f)), v)
                                       for f, v in sorted(got_failed.items()))))
    return got_failed


def main():
    drv = sys.argv[1]
    fails = []

    def check(cond, msg):
        if not cond:
            fails.append(msg)

    # T1
    d1 = leg_dir("ref", None)
    rc, out, log1 = run(drv, d1, OUT + ["--sizes"])
    check(rc == 0, "T1: exit %d" % rc)
    ref = {f: read(d1, f) for f in files(d1)}
    sizes = stt.record_sizes(log1)
    apps = {f: b for f, b in ref.items() if f.startswith(APPENDED)}
    check(sorted(apps) == ["outloc-A.dat", "outloc-B.dat"] and all(len(sizes.get(f, [])) == NSTEP for f in apps),
          "T1: the records %s, their sizes after each step %s" % (sorted(apps), sizes))
    print("  T1: the records' sizes after each step %s" % sizes)
    need = ["snapshot-A-1.dat", "snapshot-B-1.dat", "snapshot-A.dat", "snapshot-B.dat", "source-1.tec", "source.tec",
            "popout-1.bin", "popout.bin", "end.bin", "outloc-A.dat", "outloc-B.dat"]
    missing = [f for f in need if f not in ref]
    check(not missing, "T1: missing %s (written: %s)" % (missing, sorted(ref)))
    check(parts(d1) == [], "T1: temporary files left: %s" % parts(d1))
    check(not WARN.search(out), "T1: a warning")
    if fails:
        report(fails)

    # T2
    d = leg_dir("open", None)
    os.mkdir(os.path.join(d, "OUTPUT", "snapshot-A-1.part.dat"))
    os.mkdir(os.path.join(d, "OUTPUT", "source-1.part.tec"))
    previous = b"the previous snapshot-A-1.dat\n"
    open(os.path.join(d, "OUTPUT", "snapshot-A-1.dat"), "wb").write(previous)
    rc, out, _ = run(drv, d, OUT)
    check(rc == 0, "T2: exit %d" % rc)
    warned = WARN.findall(out)
    check(sorted(w[0] for w in warned) == ["snapshot-A-1.dat", "source-1.tec"],
          "T2: warnings %s, expected one for snapshot-A-1.dat and one for source-1.tec" % warned)
    check(all(int(w[1]) > 0 for w in warned), "T2: a status not > 0: %s" % warned)
    check(read(d, "snapshot-A-1.dat") == previous, "T2: snapshot-A-1.dat is not the previous file")
    check(not os.path.exists(os.path.join(d, "OUTPUT", "source-1.tec")), "T2: a source-1.tec")
    for f in ref:
        if f not in ("snapshot-A-1.dat", "source-1.tec"):
            check(f in files(d) and read(d, f) == ref[f], "T2: OUTPUT/%s is not T1's" % f)
    check(parts(d) == ["snapshot-A-1.part.dat", "source-1.part.tec"], "T2: temporary names %s" % parts(d))

    # T3
    d = leg_dir("inplace", "atomic-output = false")
    os.mkdir(os.path.join(d, "OUTPUT", "snapshot-A-1.part.dat"))
    os.mkdir(os.path.join(d, "OUTPUT", "source-1.part.tec"))
    rc, out, _ = run(drv, d, OUT)
    check(rc == 0, "T3: exit %d" % rc)
    check(not WARN.search(out), "T3: a warning: %s" % WARN.findall(out))
    check(files(d) == sorted(ref), "T3: files %s, T1's %s" % (files(d), sorted(ref)))
    for f in ref:
        check(f in files(d) and read(d, f) == ref[f], "T3: OUTPUT/%s is not T1's" % f)
    for p in ("snapshot-A-1.part.dat", "source-1.part.tec"):
        q = os.path.join(d, "OUTPUT", p)
        check(os.path.isdir(q) and os.listdir(q) == [], "T3: OUTPUT/%s is not the empty directory planted" % p)

    # T4
    limit = len(ref["outloc-A.dat"]) - 1
    if limit < KMP_MIN:
        report(fails + ["T4: T1's outloc-A.dat is %d bytes: a limit one byte less is under %d, at which the OpenMP "
                        "runtime leaves an empty registration file in /dev/shm (more exits in pop.txt)"
                        % (limit + 1, KMP_MIN)])
    d = leg_dir("full", None)
    rc, out, _ = run(drv, d, OUT, fsize=limit)
    check(rc == 0, "T4: exit %d" % rc)
    warned = [w[0] for w in WARN.findall(out)]
    for f, b in sorted(ref.items()):
        n = warned.count(f)
        there = f in files(d)
        if f.startswith(APPENDED):
            continue
        if len(b) <= limit:
            check(n == 0 and there and read(d, f) == b, "T4: OUTPUT/%s (%d bytes) is not T1's" % (f, len(b)))
        else:
            check(n == 1 and not there, "T4: OUTPUT/%s (%d bytes): %d warning(s), %s" % (f, len(b), n,
                                                                                    "there" if there else "absent"))
    failed = appended(check, "T4", d, out, apps, sizes, [limit] * NSTEP)
    check(failed["outloc-A.dat"], "T4: no step of outloc-A.dat failed at the limit %d" % limit)
    check(all(w in ref for w in warned), "T4: warnings on files T1 did not write: %s" % warned)
    above = sorted(f for f, b in ref.items() if len(b) > limit)
    check(all(f in above for f in ("snapshot-A-1.dat", "outloc-A.dat", "popout-1.bin", "source-1.tec")) and
          "snapshot-B-1.dat" not in above, "T4: the limit %d leaves %s above it" % (limit, above))
    check(parts(d) == [], "T4: temporary files left: %s" % parts(d))

    # T5
    d = leg_dir("status", None)
    os.mkdir(os.path.join(d, "OUTPUT", "q.bin"))
    for path, fsize, ok in (("OUTPUT/p.part.bin", None, True), ("OUTPUT/q.bin", None, False),
                            ("OUTPUT/r.bin", limit, False)):
        rc, out, log = run(drv, d, ["popstat", path], fsize=fsize)
        check(rc == 0, "T5 %s: exit %d" % (path, rc))
        m = re.search(r"^POPSTAT (-?\d+)$", log, re.M)
        st = int(m.group(1)) if m else None
        check(not WARN.search(out), "T5 %s: a warning (the caller warns)" % path)
        if ok:
            check(st == 0 and os.path.isfile(os.path.join(d, path)) and os.path.getsize(os.path.join(d, path)) > 0,
                  "T5 %s: POPSTAT %s, file %s" % (path, st, os.path.exists(os.path.join(d, path))))
        else:
            check(st is not None and st > 0, "T5 %s: POPSTAT %s, expected > 0" % (path, st))
    check(os.path.isdir(os.path.join(d, "OUTPUT", "q.bin")), "T5: OUTPUT/q.bin is not the directory planted")
    p = os.path.join(d, "OUTPUT", "p.part.bin")
    check(os.path.isfile(p) and os.path.getsize(p) > limit,
          "T5: OUTPUT/p.part.bin (%s bytes) is not larger than the limit %d of r.bin"
          % (os.path.getsize(p) if os.path.isfile(p) else "no", limit))
    check(not os.path.exists(os.path.join(d, "OUTPUT", "r.bin")), "T5: OUTPUT/r.bin written in part")

    # T6: a version-4 population file (sites), written whole and under a limit inside its slots
    v4 = os.path.join(HERE, "OUTPUT", "v4")
    shutil.rmtree(v4, ignore_errors=True)
    deck = it.make_deck(os.path.join(v4, "deck"), ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1])
    d = it.write_case(os.path.join(v4, "leg"), deck, "step-atomic T6: a version-4 population file",
                      pop="population = pop4.txt")
    with open(os.path.join(d, "pop4.txt"), "w") as f:
        f.write("material x y z u v w T d N\n")
        for k in range(20):
            f.write("A %.6f %.6f %.6f 10.0 0.0 0.0 300.0 1e-05 100000.0\n"
                    % (0.01 + 0.0065 * k, 0.0125 + 0.025 * (k % 2), 0.0125 + 0.025 * ((k // 2) % 2)))
    slot4 = 148
    for path, fsize, ok in (("OUTPUT/p4.part.bin", None, True), ("OUTPUT/r4.bin", KMP_MIN, False)):
        rc, out, log = run(drv, d, ["popstat", path], fsize=fsize)
        check(rc == 0, "T6 %s: exit %d" % (path, rc))
        m = re.search(r"^POPSTAT (-?\d+)$", log, re.M)
        st = int(m.group(1)) if m else None
        check(not WARN.search(out), "T6 %s: a warning (the caller warns)" % path)
        q = os.path.join(d, path)
        if ok:
            b = open(q, "rb").read() if os.path.isfile(q) else b""
            ver = struct.unpack("<i", b[8:12])[0] if len(b) >= 12 and b[:8] == b"IGLOOPOP" else None
            check(st == 0 and ver == 4 and len(b) > KMP_MIN + slot4,
                  "T6 %s: POPSTAT %s, version %s, %d bytes (expected 0, 4, more than %d)"
                  % (path, st, ver, len(b), KMP_MIN + slot4))
        else:
            check(st is not None and st > 0, "T6 %s: POPSTAT %s, expected > 0" % (path, st))
            check(not os.path.exists(q), "T6: %s written in part" % path)

    places_pop = {}
    for path, q in (("p", os.path.join(HERE, "OUTPUT", "status", "OUTPUT", "p.part.bin")),
                    ("p4", os.path.join(v4, "leg", "OUTPUT", "p4.part.bin"))):
        places_pop[path] = os.path.getsize(q) if os.path.isfile(q) else 0

    # T7, T8: the record this run could not begin at its first step (its previous file read-only) is begun again at the
    # next step, the other record on its own state
    def short(n):
        return ["out", 1, 2.0e-3, n, 2, "number", 0, 0, 0, "OUTPUT/end.bin"]
    # T7 and T8 stop when their references fail (a failure of the legs above does not stop them)
    n7 = len(fails)
    refs = {}
    for n in (1, 2):
        dr = it.write_case(os.path.join(v4, "ref%d" % n), deck, "step-atomic T7: %d step(s) on T6's deck" % n,
                           pop="population = ../leg/pop4.txt")
        rc, out, _ = run(drv, dr, short(n))
        check(rc == 0 and not WARN.search(out), "T7 ref%d: exit %d, warnings %s" % (n, rc, WARN.findall(out)))
        refs[n] = {f: read(dr, f) for f in ("outloc-A.bin", "injection-A.bin")}
    for f, b in refs[2].items():
        check(b is not None and refs[1][f] is not None and len(b) > len(refs[1][f]),
              "T7: %s of 1 step (%s bytes) and 2 steps (%s bytes): no rows after the first step"
              % (f, None if refs[1][f] is None else len(refs[1][f]), None if b is None else len(b)))
    e1 = refs[1]["outloc-A.bin"]
    check(e1 is not None and len(e1) > ipf.read_header(e1)["header_size"], "T7: no exit row at the first step")
    if len(fails) > n7:
        report(fails)
    previous = b"the previous run's record\n"
    for tag, f, other in (("T7", "outloc-A.bin", "injection-A.bin"), ("T8", "injection-A.bin", "outloc-A.bin")):
        d = it.write_case(os.path.join(v4, tag.lower()), deck, "step-atomic %s: %s begun at step 2" % (tag, f),
                          pop="population = ../leg/pop4.txt")
        q = os.path.join(d, "OUTPUT", f)
        open(q, "wb").write(previous)
        os.chmod(q, 0o444)
        if os.access(q, os.W_OK):
            report(fails + ["%s: OUTPUT/%s, made read-only, is writable by this user (root?): the leg cannot plant its "
                            "obstacle" % (tag, f)])
        rc, out, log = run(drv, d, short(2) + ["--after-step", 1, "chmod 0644 OUTPUT/" + f])
        check(rc == 0, "%s: exit %d" % (tag, rc))
        check(("AFTER 1 chmod 0644 OUTPUT/" + f) in log, "%s: no AFTER line in the step log" % tag)
        warned = WARN.findall(out)
        check([w[0] for w in warned] == [f] and all(int(w[1]) > 0 for w in warned),
              "%s: warnings %s, expected one for %s" % (tag, warned, f))
        got, r2 = read(d, f), refs[2][f]
        want = r2[:ipf.read_header(r2)["header_size"]] + r2[len(refs[1][f]):]
        check(got == want, "%s: %s holds %s bytes, %s (expected %d: the 2-step run's header and its step-2 rows)"
              % (tag, f, None if got is None else len(got),
                 "the previous file first" if got and got.startswith(previous) else "not the previous file first",
                 len(want)))
        check(read(d, other) == refs[2][other], "%s: %s is not the 2-step run's" % (tag, other))
        check(parts(d) == [], "%s: temporary files left: %s" % (tag, parts(d)))

    # T9: T4's rule at limits placed in each file of T1
    def places(sizes):
        return sorted(set(x for n in sizes for x in (n // 2, n - 600, n - 1) if x >= KMP_MIN))
    lims = [x for x in places(len(b) for b in ref.values()) if x != limit]
    check(len(lims) >= 6, "T9: %d limits at least %d bytes in the files of T1" % (len(lims), KMP_MIN))
    for lim in lims:
        tag = "T9 at %d bytes" % lim
        d = leg_dir("place-%d" % lim, None)
        rc, out, _ = run(drv, d, OUT, fsize=lim)
        check(rc == 0, "%s: exit %d" % (tag, rc))
        warned = [w[0] for w in WARN.findall(out)]
        for f, b in sorted(ref.items()):
            n = warned.count(f)
            there = f in files(d)
            if f.startswith(APPENDED):
                continue
            if len(b) <= lim:
                check(n == 0 and there and read(d, f) == b, "%s: OUTPUT/%s (%d bytes) is not T1's" % (tag, f, len(b)))
            else:
                check(n == 1 and not there, "%s: OUTPUT/%s (%d bytes): %d warning(s), %s"
                      % (tag, f, len(b), n, "there" if there else "absent"))
        appended(check, tag, d, out, apps, sizes, [lim] * NSTEP)
        check(all(w in ref for w in warned), "%s: warnings on files T1 did not write: %s" % (tag, warned))
        check(parts(d) == [], "%s: temporary files left: %s" % (tag, parts(d)))
    # T5's and T6's failed popstat at limits placed in their population files
    for key, leg, size in (("p", "status", places_pop["p"]), ("p4", "v4/leg", places_pop["p4"])):
        lp = places([size])
        check(len(lp) >= 2, "T9: %d limits at least %d bytes in %s.part.bin (%d bytes)" % (len(lp), KMP_MIN, key, size))
        d = os.path.join(HERE, "OUTPUT", leg)
        for lim in lp:
            path = "OUTPUT/%s-cut-%d.bin" % (key, lim)
            rc, out, log = run(drv, d, ["popstat", path], fsize=lim)
            m = re.search(r"^POPSTAT (-?\d+)$", log, re.M)
            st = int(m.group(1)) if m else None
            check(rc == 0 and st is not None and st > 0 and not WARN.search(out) and
                  not os.path.exists(os.path.join(d, path)), "T9 %s at %d bytes: exit %d, POPSTAT %s, %s, %s"
                  % (path, lim, rc, st, "a warning" if WARN.search(out) else "no warning",
                     "the file there" if os.path.exists(os.path.join(d, path)) else "no file"))

    # T10: a step whose rows do not fit, then a later, smaller step that fits once the record is cut back
    steps = {f: stt.record_steps(b, sizes[f]) for f, b in apps.items()}
    pair = None
    for f in sorted(apps):
        rows = steps[f][1]
        for a in range(2, NSTEP + 1):
            for b in range(a + 1, NSTEP + 1):
                if pair is None and 0 < len(rows[b - 1]) < len(rows[a - 1]):
                    pair = (f, a, b)
    check(pair is not None, "T10: no step of T1's exit records followed by a smaller one")
    if pair:
        f, a, b = pair
        head, rows = steps[f]
        lim = sizes[f][a - 2] + len(rows[b - 1])
        d = leg_dir("later", None)
        rc, out, _ = run(drv, d, OUT + ["--fsize", a, lim])
        check(rc == 0, "T10: exit %d" % rc)
        failed = appended(check, "T10", d, out, apps, sizes, [None] * (a - 1) + [lim] * (NSTEP - a + 1))[f]
        done = [k for k in range(a + 1, NSTEP + 1) if rows[k - 1] and k not in [x for x, _ in failed]]
        check(failed and failed[0][0] == a and done, "T10: %s from step %d at %d bytes: steps failed %s, steps "
              "appended after step %d %s (a later step appended is what the leg is for)" % (f, a, lim, failed, a, done))
        print("  T10: %s, step %d (%d bytes of rows) before step %d (%d), the limit %d bytes from step %d: steps "
              "appended after the failed one %s" % (f, a, len(rows[a - 1]), b, len(rows[b - 1]), lim, a, done))
        # only step a limited, one byte past the record's size before it: the one-go record without step a's rows
        d = leg_dir("later-one", None)
        lim = sizes[f][a - 2] + 1
        rc, out, _ = run(drv, d, OUT + ["--fsize", a, lim, "--fsize", a + 1, -1])
        check(rc == 0, "T10 one: exit %d" % rc)
        appended(check, "T10 one", d, out, apps, sizes, [None] * (a - 1) + [lim] + [None] * (NSTEP - a))
        check(read(d, f) == head + b"".join(rows[:a - 1]) + b"".join(rows[a:]),
              "T10 one: OUTPUT/%s is not T1's without the rows of step %d" % (f, a))

    # T11: a failed append whose cut-back fails (the record a link to /dev/full for one step): its length unknown to
    # every save after it, the later steps appended to the file put back
    f = "outloc-A.dat"
    head, rows = steps[f]
    j = next((k for k in range(2, NSTEP) if rows[k - 1] and any(rows[k:])), None)
    check(j is not None and os.path.exists(FULL), "T11: no step of %s with rows before another (%s), or no %s"
          % (f, [len(r) for r in rows], FULL))
    if j is not None and os.path.exists(FULL):
        d = leg_dir("full-device", None)
        rc, out, log = run(drv, d, ["out", 1, 1.0e-4, NSTEP, j, "number", 0, 0, 0, "OUTPUT/end.bin",
                                    "--after-step", j - 1,
                                    "cp OUTPUT/%s keep.dat && ln -sf %s OUTPUT/%s" % (f, FULL, f),
                                    "--after-step", j, "rm OUTPUT/%s && cp keep.dat OUTPUT/%s" % (f, f)])
        check(rc == 0 and log.count("AFTER ") == 2, "T11: exit %d, %d AFTER lines" % (rc, log.count("AFTER ")))
        got = read(d, f)
        check(got == head + b"".join(rows[:j - 1]) + b"".join(rows[j:]) and
              not os.path.islink(os.path.join(d, "OUTPUT", f)),
              "T11: OUTPUT/%s holds %s, expected T1's without the rows of step %d" % (f, nbytes(got), j))
        warned = [w[0] for w in WARN.findall(out)]
        check(warned.count(f) == 1 and [g for g in LOST.findall(out)] == [f] and not CUT.findall(out) and
              not GONE.findall(out), "T11: %d 'was not written', cut-backs failed %s, cut %s, removed %s (expected 1, "
              "[%s], none, none)" % (warned.count(f), LOST.findall(out), CUT.findall(out), GONE.findall(out), f))
        saves = ["popout-%d.bin" % k for k in range(1, NSTEP // j + 1)] + ["end.bin"]
        at = [j * k for k in range(1, NSTEP // j + 1)] + [NSTEP]
        for p, s in zip(saves, at):
            rec = stt.pop_records(os.path.join(d, "OUTPUT", p), fails, "T11 " + p)
            if rec is None:
                continue
            nb = sizes["outloc-B.dat"][s - 1]
            want = [(-2, 0), (nb, stt.crc64(ref["outloc-B.dat"][max(0, nb - 4096):nb]))]
            check([m["exit"] for m in rec["mats"]] == want, "T11: %s (step %d) records the exit records %s, "
                  "expected %s (A: unknown)" % (p, s, [m["exit"] for m in rec["mats"]], want))
            check(out.count(SAVE_LOST % (f, p)) == 1, "T11: %s: the save's warning for %s %d time(s)"
                  % (p, f, out.count(SAVE_LOST % (f, p))))
            print("  T11: step %d through /dev/full; %s (step %d) records the exit records %r" %
                  (j, p, s, [m["exit"] for m in rec["mats"]]))

    # T11b: T11's failed cut-back, then the record removed: the next step begins it anew, and the saves after it
    # record its length again
    if j is not None and os.path.exists(FULL):
        d = leg_dir("full-device-anew", None)
        rc, out, log = run(drv, d, ["out", 1, 1.0e-4, NSTEP, j, "number", 0, 0, 0, "OUTPUT/end.bin",
                                    "--after-step", j - 1, "ln -sf %s OUTPUT/%s" % (FULL, f),
                                    "--after-step", j, "rm OUTPUT/%s" % f])
        got = read(d, f)
        check(rc == 0 and LOST.findall(out) == [f] and got == head + b"".join(rows[j:]), "T11b: exit %d, cut-backs "
              "failed %s, OUTPUT/%s holds %s (expected the header and T1's rows after step %d)"
              % (rc, LOST.findall(out), f, nbytes(got), j))
        rec = stt.pop_records(os.path.join(d, "OUTPUT", "end.bin"), fails, "T11b end.bin")
        if rec is not None and got is not None:
            check(rec["mats"][0]["exit"] == (len(got), stt.crc64(got[-4096:])), "T11b: end.bin records %s as %r, "
                  "expected its %d bytes (begun anew) and their check" % (f, rec["mats"][0]["exit"], len(got)))
        # the save of step j comes after the removal: a lost record, no file at its path
        rec = stt.pop_records(os.path.join(d, "OUTPUT", "popout-1.bin"), fails, "T11b popout-1.bin")
        n1 = out.count(SAVE_LOST % (f, "popout-1.bin"))
        check(rec is not None and rec["mats"][0]["exit"] == (-2, 0) and n1 == 1, "T11b: popout-1.bin (step %d, the "
              "file removed) records %s as %r, the save's warning %d time(s) (expected (-2, 0), once)"
              % (j, f, rec["mats"][0]["exit"] if rec else None, n1))

    # T11c: T11 with the file put back write-only: a save looks at no file of a record whose cut-back failed (its sync
    # would fail on a file it cannot read)
    if os.geteuid() == 0:
        print("  T11c: SKIP (root reads a write-only file)")
        SKIPPED.append("T11c")
    elif j is not None and os.path.exists(FULL):
        d = leg_dir("full-device-wo", None)
        rc, out, log = run(drv, d, ["out", 1, 1.0e-4, NSTEP, j, "number", 0, 0, 0, "OUTPUT/end.bin",
                                    "--after-step", j - 1,
                                    "cp OUTPUT/%s keep.dat && ln -sf %s OUTPUT/%s" % (f, FULL, f),
                                    "--after-step", j,
                                    "rm OUTPUT/%s && cp keep.dat OUTPUT/%s && chmod 200 OUTPUT/%s" % (f, f, f)])
        if os.path.isfile(os.path.join(d, "OUTPUT", f)):
            os.chmod(os.path.join(d, "OUTPUT", f), 0o644)
        got = read(d, f)
        check(rc == 0 and LOST.findall(out) == [f] and got == head + b"".join(rows[:j - 1]) + b"".join(rows[j:]),
              "T11c: exit %d, cut-backs failed %s, OUTPUT/%s holds %s (expected T1's without the rows of step %d)"
              % (rc, LOST.findall(out), f, nbytes(got), j))
        saves = ["popout-%d.bin" % k for k in range(2, NSTEP // j + 1)] + ["end.bin"]
        for p in saves:
            rec = stt.pop_records(os.path.join(d, "OUTPUT", p), fails, "T11c " + p)
            check(rec is not None and rec["mats"][0]["exit"] == (-2, 0) and out.count(SAVE_LOST % (f, p)) == 1,
                  "T11c: %s records %s as %r, the save's warning %d time(s) (expected (-2, 0), once)"
                  % (p, f, rec["mats"][0]["exit"] if rec else None, out.count(SAVE_LOST % (f, p))))
        print("  T11c: %d saves after step %d with the file write-only, the save's warnings %d" %
              (len(saves), j, sum(out.count(SAVE_LOST % (f, p)) for p in saves)))

    # T11d: T11's failed cut-back and the file put back, then a later step with rows whose cut-back works (its limit
    # one byte past the record's size before it): the record stays lost, every save after it records it unknown
    k = next((x for x in range(j + 1, NSTEP + 1) if rows[x - 1]), None) if j is not None else None
    if k is not None and os.path.exists(FULL):
        d = leg_dir("full-device-then-cut", None)
        before = len(head) + sum(len(r) for r in rows[:j - 1]) + sum(len(r) for r in rows[j:k - 1])
        rc, out, log = run(drv, d, ["out", 1, 1.0e-4, NSTEP, j, "number", 0, 0, 0, "OUTPUT/end.bin",
                                    "--after-step", j - 1,
                                    "cp OUTPUT/%s keep.dat && ln -sf %s OUTPUT/%s" % (f, FULL, f),
                                    "--after-step", j, "rm OUTPUT/%s && cp keep.dat OUTPUT/%s" % (f, f),
                                    "--fsize", k, before + 1, "--fsize", k + 1, -1])
        got = read(d, f)
        want = head + b"".join(rows[:j - 1]) + b"".join(rows[j:k - 1]) + b"".join(rows[k:])
        cut = [(g, int(n)) for g, n in CUT.findall(out)]
        check(rc == 0 and got == want and LOST.findall(out) == [f] and cut == [(f, before)],
              "T11d: exit %d, OUTPUT/%s holds %s (expected T1's without the rows of steps %d and %d), cut-backs "
              "failed %s, cut %s (expected [%s], [(%s, %d)])" % (rc, f, nbytes(got), j, k, LOST.findall(out), cut, f,
                                                                f, before))
        saves = [("popout-%d.bin" % m, j * m) for m in range(1, NSTEP // j + 1) if j * m >= k] + [("end.bin", NSTEP)]
        for p, at in saves:
            rec = stt.pop_records(os.path.join(d, "OUTPUT", p), fails, "T11d " + p)
            n1 = out.count(SAVE_LOST % (f, p))
            check(rec is not None and rec["mats"][0]["exit"] == (-2, 0) and n1 == 1, "T11d: %s (step %d) records %s "
                  "as %r, the save's warning %d time(s) (expected (-2, 0), once)"
                  % (p, at, f, rec["mats"][0]["exit"] if rec else None, n1))
        print("  T11d: step %d through /dev/full, step %d cut back to %d bytes; %d saves after it" %
              (j, k, before, len(saves)))

    # T12: the cut-back itself (stepdrive truncate: IGLOO_records rec_truncate) on a file, past the lengths it takes,
    # and on paths POSIX truncate refuses
    d = leg_dir("truncate", None)
    x = os.path.join(d, "OUTPUT", "x.bin")
    open(x, "wb").write(b"0123456789")
    os.mkdir(os.path.join(d, "OUTPUT", "dir"))

    def trunc(path, n):
        rc, out, log = run(drv, d, ["truncate", path, n])
        m = re.search(r"^TRUNC (-?\d+)$", log, re.M)
        return rc, (int(m.group(1)) if m else None)
    for path, n, want, size in (("OUTPUT/x.bin", 4, 0, 4), ("OUTPUT/x.bin", 4, 0, 4), ("OUTPUT/x.bin", -1, -2, 4),
                                ("OUTPUT/dir", 0, -1, None), (FULL, 0, -1, None), ("OUTPUT/none.bin", 0, -1, None)):
        rc, got = trunc(path, n)
        print("  T12: truncate %s to %d: status %s" % (path, n, got))
        check(rc == 0 and got == want and (size is None or os.path.getsize(x) == size),
              "T12: truncate %s to %d: exit %d, status %s, x.bin %d bytes (expected %d%s)"
              % (path, n, rc, got, os.path.getsize(x), want, "" if size is None else ", %d bytes" % size))
    check(not os.path.exists(os.path.join(d, "OUTPUT", "none.bin")), "T12: a file at a path truncate refused")

    # T13: deck D in text and binary, the exit and release records under limits at a header's end, one byte inside it
    # and past it, inside the first row of the first step with rows, at a step's end, at a row's end inside a step, one
    # byte inside the first row of a middle and of the last step, at the one-go file's end (each from the first step)
    deck_d = it.make_deck(os.path.join(HERE, "OUTPUT", "deck-d"),
                          ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1])
    dref = {}
    for fmt, ext in (("ascii", "dat"), ("binary", "bin")):
        recs = ["outloc-A." + ext, "injection-A." + ext]
        dr = it.write_case(os.path.join(HERE, "OUTPUT", "d-%s-ref" % ext), deck_d, "step-atomic T13: deck D", fmt=fmt)
        rc, out, log = run(drv, dr, ["run", 3, DT_D, N_D, "OUTPUT/end.bin", "--sizes"])
        brefs = {g: read(dr, g) for g in recs}
        bsz = stt.record_sizes(log)
        ok = rc == 0 and not WARN.search(out) and all(brefs.values()) and all(len(bsz.get(g, [])) == N_D for g in recs)
        check(ok, "T13 %s ref: exit %d, records %s, sizes %s" % (fmt, rc, [nbytes(b) for b in brefs.values()], bsz))
        if not ok:
            continue
        dref[fmt] = (brefs, bsz)
        lims = set()
        for g in recs:
            head, rows = stt.record_steps(brefs[g], bsz[g])
            S = [len(head)] + bsz[g]
            ks = [k for k in range(1, N_D + 1) if rows[k - 1]]
            mid, last = ks[len(ks) // 2], ks[-1]
            row = struct.unpack_from("<q", brefs[g], 24)[0] if ext == "bin" else rows[mid - 1].index(b"\n") + 1
            check(len(ks) >= 3 and len(rows[mid - 1]) > row, "T13 %s %s: steps with rows %s, step %d's rows %d bytes"
                  % (fmt, g, ks, mid, len(rows[mid - 1])))
            lims |= {len(head) - 1, len(head), len(head) + 1, S[ks[0] - 1] + 1, S[mid], S[mid - 1] + row,
                     S[mid - 1] + 1, S[last - 1] + 1, S[last]}
        print("  T13 %s: %d limits %s" % (fmt, len(lims), sorted(lims)))
        for lim in sorted(lims):
            tag = "T13 %s at %d bytes" % (fmt, lim)
            d = it.write_case(os.path.join(HERE, "OUTPUT", "d-%s-%d" % (ext, lim)), deck_d, tag, fmt=fmt)
            rc, out, _ = run(drv, d, ["run", 3, DT_D, N_D, "OUTPUT/end.bin", "--fsize", 1, lim])
            check(rc == 0, "%s: exit %d" % (tag, rc))
            appended(check, tag, d, out, brefs, bsz, [lim] * N_D)

    # T14: a step that begins a record and fails leaves no file, and the next step begins it: deck D's records limited
    # at step 1 to one byte inside the smaller header (both begin with the header alone there); deck D's release
    # record removed after step 4 and limited at step 5 to one byte past its header (begun with rows there)
    for fmt, ext in (("ascii", "dat"), ("binary", "bin")):
        if fmt not in dref:
            continue
        brefs, bsz = dref[fmt]
        recs = sorted(brefs)
        steps_d = {g: stt.record_steps(brefs[g], bsz[g]) for g in recs}
        lim = min(len(steps_d[g][0]) for g in recs) - 1
        gone = " && ".join("test ! -e OUTPUT/" + g for g in recs)
        d = it.write_case(os.path.join(HERE, "OUTPUT", "d-%s-begin" % ext), deck_d, "step-atomic T14", fmt=fmt)
        rc, out, log = run(drv, d, ["run", 3, DT_D, N_D, "OUTPUT/end.bin", "--fsize", 1, lim, "--fsize", 2, -1,
                                    "--after-step", 1, gone])
        check(rc == 0 and ("AFTER 1 " + gone) in log, "T14 %s: exit %d, %s: a file of a failed first step after it"
              % (fmt, rc, "an AFTER line" if "AFTER 1" in log else "no AFTER line"))
        failed = appended(check, "T14 " + fmt, d, out, brefs, bsz, [lim] + [None] * (N_D - 1))
        check(all(failed[g] == [(1, None)] for g in recs), "T14 %s: steps failed %s, expected step 1's begin in each"
              % (fmt, failed))
        g = "injection-A." + ext
        head, rows = steps_d[g]
        check(all(rows[k] for k in range(3, 6)), "T14 %s: %s rows at steps 4-6 %s" % (fmt, g, [len(r) for r in rows]))
        d = it.write_case(os.path.join(HERE, "OUTPUT", "d-%s-again" % ext), deck_d, "step-atomic T14", fmt=fmt)
        rc, out, log = run(drv, d, ["run", 3, DT_D, N_D, "OUTPUT/end.bin", "--fsize", 5, len(head) + 1,
                                    "--fsize", 6, -1, "--after-step", 4, "rm OUTPUT/" + g,
                                    "--after-step", 5, "test ! -e OUTPUT/" + g])
        check(rc == 0 and ("AFTER 5 test ! -e OUTPUT/" + g) in log, "T14 %s again: exit %d, %s: a file of the failed "
              "step 5 after it" % (fmt, rc, "an AFTER line" if "AFTER 5" in log else "no AFTER line"))
        warned = [w[0] for w in WARN.findall(out)]
        check(read(d, g) == head + b"".join(rows[5:]) and warned == [g] and GONE.findall(out) == [g] and
              not CUT.findall(out) and not LOST.findall(out), "T14 %s again: OUTPUT/%s holds %s (expected the one-go "
              "header and the rows of steps 6-%d), warnings %s, removed %s" % (fmt, g, nbytes(read(d, g)), N_D,
                                                                               warned, GONE.findall(out)))
        g = "outloc-A." + ext
        check(read(d, g) == brefs[g], "T14 %s again: OUTPUT/%s is not the one-go file" % (fmt, g))

    # T16: a link at the path of a record whose first write fails: kept, its target emptied, the next step begins the
    # record through it (deck D's release record, removed after step 4 and replaced by a link to a file not yet
    # there, step 5 limited one byte past the header); a link to /dev/full at the exit record from the start: kept and
    # not emptied (a device), every step's write fails, no record
    for fmt, ext in (("ascii", "dat"), ("binary", "bin")):
        if fmt not in dref:
            continue
        brefs, bsz = dref[fmt]
        g = "injection-A." + ext
        head, rows = stt.record_steps(brefs[g], bsz[g])
        d = it.write_case(os.path.join(HERE, "OUTPUT", "d-%s-link" % ext), deck_d, "step-atomic T16", fmt=fmt)
        tgt = "tgt-" + g
        after5 = "test -L OUTPUT/%s && test -f %s && test ! -s %s" % (g, tgt, tgt)
        rc, out, log = run(drv, d, ["run", 3, DT_D, N_D, "OUTPUT/end.bin", "--fsize", 5, len(head) + 1,
                                    "--fsize", 6, -1, "--after-step", 4, "rm OUTPUT/%s && ln -s ../%s OUTPUT/%s"
                                    % (g, tgt, g), "--after-step", 5, after5])
        check(rc == 0 and ("AFTER 5 " + after5) in log, "T16 %s: exit %d, %s: the link gone or its target not empty "
              "after the failed step 5" % (fmt, rc, "an AFTER line" if "AFTER 5" in log else "no AFTER line"))
        got = read(d, g)
        warned = [w[0] for w in WARN.findall(out)]
        check(os.path.islink(os.path.join(d, "OUTPUT", g)) and got == head + b"".join(rows[5:]),
              "T16 %s: OUTPUT/%s %s, holds %s through it (expected a link, the one-go header and the rows of steps "
              "6-%d)" % (fmt, g, "a link" if os.path.islink(os.path.join(d, "OUTPUT", g)) else "not a link",
                         nbytes(got), N_D))
        check(warned == [g] and EMPTIED.findall(out) == [g] and not GONE.findall(out) and not KEPT.findall(out) and
              not CUT.findall(out) and not LOST.findall(out), "T16 %s: warnings %s, emptied %s, removed %s, kept %s, "
              "cut %s, failed %s (expected one warning and one emptied for %s)" % (fmt, warned, EMPTIED.findall(out),
                                                                                  GONE.findall(out),
                                                                                  KEPT.findall(out),
                                                                                  CUT.findall(out),
                                                                                  LOST.findall(out), g))
        check(read(d, "outloc-A." + ext) == brefs["outloc-A." + ext], "T16 %s: OUTPUT/outloc-A.%s is not the one-go "
              "file" % (fmt, ext))
        # the device
        g = "outloc-A." + ext
        d = it.write_case(os.path.join(HERE, "OUTPUT", "d-%s-device" % ext), deck_d, "step-atomic T16", fmt=fmt)
        os.symlink(FULL, os.path.join(d, "OUTPUT", g))
        rc, out, log = run(drv, d, ["run", 3, DT_D, N_D, "OUTPUT/end.bin"])
        warned = [w[0] for w in WARN.findall(out)]
        check(rc == 0 and os.path.islink(os.path.join(d, "OUTPUT", g)) and
              os.readlink(os.path.join(d, "OUTPUT", g)) == FULL and warned.count(g) == N_D and
              KEPT.findall(out) == [g] * N_D and not GONE.findall(out) and not EMPTIED.findall(out),
              "T16 %s device: exit %d, OUTPUT/%s %s, warnings %d, kept %d, removed %s, emptied %s (expected the link "
              "to %s, %d of each, none)" % (fmt, rc, g, "a link" if os.path.islink(os.path.join(d, "OUTPUT", g))
                                            else "not a link", warned.count(g), len(KEPT.findall(out)),
                                            GONE.findall(out), EMPTIED.findall(out), FULL, N_D))
        rec = stt.pop_records(os.path.join(d, "OUTPUT", "end.bin"), fails, "T16 end.bin")
        check(rec is not None and rec["mats"][0]["exit"] == (-1, 0), "T16 %s device: end.bin records %s as %r "
              "(expected (-1, 0): no record of the run)" % (fmt, g, rec["mats"][0]["exit"] if rec else None))
        print("  T16 %s device: %d steps failed, %s at OUTPUT/%s" %
              (fmt, warned.count(g), "a link" if os.path.islink(os.path.join(d, "OUTPUT", g)) else "no link", g))

    # T17: a first write that fails in a directory without write permission (the removal refused): the file emptied,
    # kept, the next step begins it (deck D, both records limited at steps 1-2 one byte inside the smaller header;
    # after step 1 a file at the exit record's path and OUTPUT read-only, after step 2 writable again)
    if os.geteuid() == 0:
        print("  T17: SKIP (root removes a file from a directory without write permission)")
        SKIPPED.append("T17")
    for fmt, ext in (("ascii", "dat"), ("binary", "bin")):
        if fmt not in dref or os.geteuid() == 0:
            continue
        brefs, bsz = dref[fmt]
        recs = sorted(brefs)
        steps_d = {g: stt.record_steps(brefs[g], bsz[g]) for g in recs}
        lim = min(len(steps_d[g][0]) for g in recs) - 1
        g, o = "outloc-A." + ext, "injection-A." + ext
        # a killed run's read-only OUTPUT of this leg made writable again, then the leg's folder removed
        left = os.path.join(HERE, "OUTPUT", "d-%s-nounlink" % ext)
        if os.path.isdir(os.path.join(left, "OUTPUT")) and not os.path.islink(os.path.join(left, "OUTPUT")):
            os.chmod(os.path.join(left, "OUTPUT"), 0o755)
        shutil.rmtree(left, ignore_errors=True)
        d = it.write_case(os.path.join(HERE, "OUTPUT", "d-%s-nounlink" % ext), deck_d, "step-atomic T17", fmt=fmt)
        after2 = "chmod 755 OUTPUT && test -f OUTPUT/%s && test ! -s OUTPUT/%s && test ! -e OUTPUT/%s" % (g, g, o)
        try:
            rc, out, log = run(drv, d, ["run", 3, DT_D, N_D, "OUTPUT/end.bin", "--fsize", 1, lim, "--fsize", 3, -1,
                                        "--after-step", 1, "echo earlier > OUTPUT/%s && chmod 555 OUTPUT" % g,
                                        "--after-step", 2, after2])
        finally:
            os.chmod(os.path.join(d, "OUTPUT"), 0o755)
        check(rc == 0 and ("AFTER 2 " + after2) in log, "T17 %s: exit %d, %s: OUTPUT/%s not an empty file after the "
              "failed step 2, or OUTPUT/%s there" % (fmt, rc, "an AFTER line" if "AFTER 2" in log else
                                                     "no AFTER line", g, o))
        warned = [w[0] for w in WARN.findall(out)]
        check(warned.count(g) == 2 and warned.count(o) == 2 and sorted(GONE.findall(out)) == sorted(recs) and
              EMPTIED.findall(out) == [g] and not KEPT.findall(out) and not stt.NEITHER.findall(out),
              "T17 %s: warnings %s, removed %s, emptied %s (expected two each, both removed at step 1, %s emptied at "
              "step 2)" % (fmt, warned, GONE.findall(out), EMPTIED.findall(out), g))
        for r in recs:
            head, rows = steps_d[r]
            check(read(d, r) == head + b"".join(rows[2:]), "T17 %s: OUTPUT/%s holds %s, expected the one-go header "
                  "and the rows of steps 3-%d" % (fmt, r, nbytes(read(d, r)), N_D))
        print("  T17 %s: warnings %d, removed %s, emptied %s" % (fmt, len(warned), GONE.findall(out),
                                                                 EMPTIED.findall(out)))

    # T15: a record made read-only for one step: the open of the step fails under every compiler (for writing
    # only), nothing to cut back, no warning but the open's; the record intact, appended to after, its length saved
    f = "outloc-A.dat"
    head, rows = steps[f]
    j = next((k for k in range(2, NSTEP) if rows[k - 1] and any(rows[k:])), None)
    if os.geteuid() == 0:
        print("  T15: SKIP (root writes a read-only file)")
        SKIPPED.append("T15")
    elif j is not None:
        d = leg_dir("read-only", None)
        rc, out, log = run(drv, d, ["out", 1, 1.0e-4, NSTEP, j, "number", 0, 0, 0, "OUTPUT/end.bin",
                                    "--after-step", j - 1, "chmod 444 OUTPUT/" + f, "--after-step", j,
                                    "chmod 644 OUTPUT/" + f])
        check(rc == 0, "T15: exit %d" % rc)
        warned = [w[0] for w in WARN.findall(out)]
        check(read(d, f) == head + b"".join(rows[:j - 1]) + b"".join(rows[j:]) and warned.count(f) == 1 and
              not CUT.findall(out) and not GONE.findall(out) and not LOST.findall(out),
              "T15: OUTPUT/%s holds %s, expected T1's without step %d's rows; warnings %s, cut %s, removed %s, "
              "failed cut-backs %s" % (f, nbytes(read(d, f)), j, warned, CUT.findall(out), GONE.findall(out),
                                      LOST.findall(out)))
        rec = stt.pop_records(os.path.join(d, "OUTPUT", "popout-1.bin"), fails, "T15 popout-1.bin")
        n = sizes[f][j - 2]
        print("  T15: step %d read-only: warnings %s, popout-1.bin records %r" %
              (j, warned, rec["mats"][0]["exit"] if rec else None))
        if rec is not None:
            check(rec["mats"][0]["exit"] == (n, stt.crc64(ref[f][max(0, n - 4096):n])), "T15: popout-1.bin (step %d) "
                  "records %s as %r, expected its %d bytes and their check" % (j, f, rec["mats"][0]["exit"], n))

    report(fails)


def report(fails):
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] step-atomic: T1-T17%s" % (" (skipped as root: %s)" % ", ".join(SKIPPED) if SKIPPED else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()

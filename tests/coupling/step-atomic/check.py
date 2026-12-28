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
              (snapshot-A-1), grid or population file absent with one warning; the larger exit record (outloc-A) cut,
              at most the limit, with a warning; no temporary file left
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
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
import igloo_particles as ipf  # noqa: E402
OUT = ["out", 1, 1.0e-4, 10, 5, "number", 1, 0, 0, "OUTPUT/end.bin"]
WARN = re.compile(r"^ \[WARNING\] OUTPUT/(\S+) was not written \(status (-?\d+)\)$", re.M)
PART = re.compile(r"(\.part\.[^./]+|\.part)$")
APPENDED = ("outloc-", "injection-")
# The smallest file-size limit a run may be given: under 1024 bytes the Intel OpenMP runtime cannot size its 1024-byte
# registration file /dev/shm/__KMP_REGISTERED_LIB_<pid>_<uid> and leaves it empty, and a later program of the same
# user given that PID dies on it (SIGBUS), also after this test is killed
KMP_MIN = 1024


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


def main():
    drv = sys.argv[1]
    fails = []

    def check(cond, msg):
        if not cond:
            fails.append(msg)

    # T1
    d1 = leg_dir("ref", None)
    rc, out, _ = run(drv, d1, OUT)
    check(rc == 0, "T1: exit %d" % rc)
    ref = {f: read(d1, f) for f in files(d1)}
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
        if len(b) <= limit:
            check(n == 0 and there and read(d, f) == b, "T4: OUTPUT/%s (%d bytes) is not T1's" % (f, len(b)))
        elif f.startswith(APPENDED):
            check(n >= 1 and there and len(read(d, f)) <= limit,
                  "T4: OUTPUT/%s: %d warning(s), %s" % (f, n, "%d bytes" % len(read(d, f)) if there else "absent"))
        else:
            check(n == 1 and not there, "T4: OUTPUT/%s (%d bytes): %d warning(s), %s" % (f, len(b), n,
                                                                                    "there" if there else "absent"))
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
            if len(b) <= lim:
                check(n == 0 and there and read(d, f) == b, "%s: OUTPUT/%s (%d bytes) is not T1's" % (tag, f, len(b)))
            elif f.startswith(APPENDED):
                check(n >= 1 and there and len(read(d, f)) <= lim, "%s: OUTPUT/%s: %d warning(s), %s"
                      % (tag, f, n, "%d bytes" % len(read(d, f)) if there else "absent"))
            else:
                check(n == 1 and not there, "%s: OUTPUT/%s (%d bytes): %d warning(s), %s"
                      % (tag, f, len(b), n, "there" if there else "absent"))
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

    report(fails)


def report(fails):
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] step-atomic: T1-T9")
    sys.exit(0)


if __name__ == "__main__":
    main()

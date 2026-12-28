#!/usr/bin/env python3
"""atomic-output: how a sweep's files take the place of the previous ones ([IGLOO-IO] atomic-output).

Deck: drag-stokes's (INPUT/ symlinked) with out-file E+S: one sweep writes the grid files source.tec and euler1.tec
(the stream writer) and the particle files trajectories-A, scatter-A, outloc-A and injection-A (.dat). Each leg runs
input.ini, one key added to [IGLOO-IO], in OUTPUT/<leg>/ at one thread:
  L1 ref       the key absent: exit 0, the six files, no temporary file (<stem>.part.<ext>, <name>.part) left, the log
               line '>> Output files: atomic-output = true (the default)'
  L2 nosync    atomic-output = nosync: the six files L1's byte for byte, no temporary file, the log line
  L3 open      a directory at the temporary names source.part.tec and trajectories-A.part.dat and a previous
               source.tec and trajectories-A.dat: exit 0, the warning '[WARNING] OUTPUT/<file> was not written (status
               N)', N > 0, once for each of the two, the two previous files as they were, the four others L1's
  L4 full      the files limited to LIMIT bytes (RLIMIT_FSIZE, SIGXFSZ blocked: the disk full past it for every file)
               and L3's previous files: the warning once for each file of L1 larger than LIMIT, each previous file as
               it was, the others L1's, no temporary file left (a write that fails mid-file removes its own)
  L5 inplace   atomic-output = false with L3's directories: no warning, the six files L1's (written in place: the
               temporary names, directories, never opened), the directories still there and empty
  L6 leftover  temporary files of a killed run: source3.part.tec, euler2.part.tec, trajectories-B.part.dat (IGLOO's)
               and gas-field.part.tec, notes.part (not IGLOO's): IGLOO's removed at set-up, before the first file is
               written (the log line ' [IGLOO] 3 temporary file(s) ... removed' before the first 'Writing tec-fomat
               file'), the two others kept, the six files L1's
  L7 late      regular files planted while the run is held after its set-up (stopped at the log line of the sweep's
               guards): source-late.part.tec (IGLOO's) and gas-late.part.tec (not IGLOO's): IGLOO's removed at the
               normal end (the log line ' [IGLOO] 1 temporary file(s) ... removed' after the last 'Writing tec-fomat
               file'), the other kept
  L8 cut       atomic-output = false with L4's limit and L3's previous files: the warning once for each file of L1
               larger than LIMIT, each of them in place, cut: at most LIMIT bytes, the first bytes of L1's file (the
               previous file replaced); the others L1's; no temporary file
  L9 places    L4 at limits placed in each file of L1: at half of it, 600 bytes and one byte before its end (each limit
               of at least FSIZE_MIN bytes, once): a run-time library's buffer (128 KiB for gfortran's unformatted
               units) loses a cut late in a file at the close, an early one at a write
An invalid value is refused by refuse-atomic-output (refusals/atomic-output).

Usage: check.py <IGLOO executable>
"""
import os
import re
import resource
import shutil
import signal
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ("source.tec", "euler1.tec", "trajectories-A.dat", "scatter-A.dat", "outloc-A.dat", "injection-A.dat")
PREVIOUS = {"source.tec": b"the previous source.tec\n", "trajectories-A.dat": b"the previous trajectories-A.dat\n"}
LIMIT = 100 * 1024
# The smallest file-size limit a run may be given: under 1024 bytes the Intel OpenMP runtime cannot size its 1024-byte
# registration file /dev/shm/__KMP_REGISTERED_LIB_<pid>_<uid> and leaves it empty, and a later program of the same
# user given that PID dies on it (SIGBUS)
FSIZE_MIN = 1024
WARN = re.compile(r"^ \[WARNING\] OUTPUT/(\S+) was not written \(status (-?\d+)\)$", re.M)
PART = re.compile(r"(\.part\.[^./]+|\.part)$")


def leg_dir(name, key):
    """OUTPUT/<name>/ with INPUT/ symlinked and input.ini holding key in [IGLOO-IO] (none: as it is)."""
    d = os.path.join(HERE, "OUTPUT", name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, "OUTPUT"))
    os.symlink(os.path.realpath(os.path.join(HERE, "INPUT")), os.path.join(d, "INPUT"))
    ini = open(os.path.join(HERE, "input.ini")).read()
    assert ini.count("[IGLOO-IO]\n") == 1
    if key:
        ini = ini.replace("[IGLOO-IO]\n", "[IGLOO-IO]\n" + key + "\n", 1)
    open(os.path.join(d, "input.ini"), "w").write(ini)
    return d


def run(exe, d, fsize=None):
    """IGLOO in d at one thread; (exit code, stdout). fsize: the largest file the run may write [bytes]."""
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
    env = dict(os.environ, OMP_NUM_THREADS="1", KMP_STACKSIZE="100M")
    # stdout and stderr through pipes: a file limit does not reach them
    p = subprocess.run([exe], cwd=d, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, preexec_fn=limits)
    out = p.stdout.decode(errors="replace")
    open(os.path.join(d, "run_out.txt"), "w").write(out)
    open(os.path.join(d, "run_err.txt"), "wb").write(p.stderr)
    return p.returncode, out


def run_held(exe, d, marker, files):
    """IGLOO in d at one thread, stopped at the first output line holding marker while files (regular, in d/OUTPUT)
    are planted, then continued; (exit code, stdout, whether the run was still going when stopped)."""
    env = dict(os.environ, OMP_NUM_THREADS="1", KMP_STACKSIZE="100M")
    p = subprocess.Popen([exe], cwd=d, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    lines, held = [], False
    try:
        for raw in p.stdout:
            line = raw.decode(errors="replace")
            lines.append(line)
            if not held and marker in line:
                held = True
                try:
                    os.kill(p.pid, signal.SIGSTOP)
                except ProcessLookupError:
                    held = False
                    continue
                going = p.poll() is None
                for f in files:
                    open(os.path.join(d, "OUTPUT", f), "w").write("planted while the run was going\n")
                os.kill(p.pid, signal.SIGCONT)
                held = going
        p.wait(timeout=600)
    finally:
        if p.poll() is None:
            p.kill()
            p.wait()
    out = "".join(lines)
    open(os.path.join(d, "run_out.txt"), "w").write(out)
    return p.returncode, out, held


def read(d, f):
    """The bytes of d/OUTPUT/f; None when it is not a file."""
    p = os.path.join(d, "OUTPUT", f)
    if not os.path.isfile(p):
        return None
    with open(p, "rb") as fh:
        return fh.read()


def parts(d):
    """The temporary names in d/OUTPUT."""
    return sorted(f for f in os.listdir(os.path.join(d, "OUTPUT")) if PART.search(f))


def plant(d, dirs):
    """L3's previous files, and its temporary names as directories when dirs."""
    for f, b in PREVIOUS.items():
        open(os.path.join(d, "OUTPUT", f), "wb").write(b)
    if dirs:
        os.mkdir(os.path.join(d, "OUTPUT", "source.part.tec"))
        os.mkdir(os.path.join(d, "OUTPUT", "trajectories-A.part.dat"))


def main():
    exe = sys.argv[1]
    fails = []

    def check(cond, msg):
        if not cond:
            fails.append(msg)

    # L1
    d1 = leg_dir("ref", None)
    rc, out = run(exe, d1)
    check(rc == 0, "L1: exit %d" % rc)
    check(">> Output files: atomic-output = true (the default)" in out, "L1: no line of the mode in force")
    ref = {}
    for f in FILES:
        if os.path.isfile(os.path.join(d1, "OUTPUT", f)):
            ref[f] = read(d1, f)
        else:
            fails.append("L1: no OUTPUT/" + f)
    check(parts(d1) == [], "L1: temporary files left: %s" % parts(d1))
    check(not WARN.search(out), "L1: a warning")
    if len(ref) != len(FILES):
        report(fails)
    big = sorted(f for f in FILES if len(ref[f]) > LIMIT)
    small = sorted(set(FILES) - set(big))
    check(len(big) >= 2 and len(small) >= 2, "L4 needs files on both sides of the limit: %s above" % big)

    # L2
    d = leg_dir("nosync", "atomic-output = nosync")
    rc, out = run(exe, d)
    check(rc == 0, "L2: exit %d" % rc)
    check(">> Output files: atomic-output = nosync\n" in out, "L2: no line of the mode in force")
    for f in FILES:
        check(read(d, f) == ref[f], "L2: OUTPUT/%s differs from L1's" % f)
    check(parts(d) == [], "L2: temporary files left: %s" % parts(d))

    # L3
    d = leg_dir("open", None)
    plant(d, True)
    rc, out = run(exe, d)
    check(rc == 0, "L3: exit %d" % rc)
    warned = WARN.findall(out)
    check(sorted(w[0] for w in warned) == sorted(PREVIOUS), "L3: warnings %s, expected one for each of %s"
          % (warned, sorted(PREVIOUS)))
    check(all(int(w[1]) > 0 for w in warned), "L3: a status not > 0: %s" % warned)
    for f in FILES:
        want = PREVIOUS.get(f, ref[f])
        check(read(d, f) == want, "L3: OUTPUT/%s is not %s" % (f, "the previous file" if f in PREVIOUS else "L1's"))
    check(parts(d) == ["source.part.tec", "trajectories-A.part.dat"], "L3: temporary names %s" % parts(d))

    def full(tag, name, limit):
        """The files limited to limit bytes with L3's previous files: a warning for each file of L1 larger than limit,
        its previous file as it was (none: no file), the others L1's, no temporary file."""
        over = sorted(f for f in FILES if len(ref[f]) > limit)
        d = leg_dir(name, None)
        plant(d, False)
        rc, out = run(exe, d, fsize=limit)
        check(rc == 0, "%s: exit %d" % (tag, rc))
        warned = WARN.findall(out)
        check(sorted(w[0] for w in warned) == over, "%s: warnings %s, expected one for each of %s"
              % (tag, warned, over))
        for f in FILES:
            if f in over:
                want = PREVIOUS.get(f)
                if want is None:
                    check(not os.path.exists(os.path.join(d, "OUTPUT", f)), "%s: OUTPUT/%s written in part" % (tag, f))
                else:
                    check(read(d, f) == want, "%s: OUTPUT/%s is not the previous file" % (tag, f))
            else:
                check(read(d, f) == ref[f], "%s: OUTPUT/%s differs from L1's" % (tag, f))
        check(parts(d) == [], "%s: temporary files left: %s" % (tag, parts(d)))

    # L4
    full("L4", "full", LIMIT)

    # L5
    d = leg_dir("inplace", "atomic-output = false")
    plant(d, True)
    rc, out = run(exe, d)
    check(rc == 0, "L5: exit %d" % rc)
    check(">> Output files: atomic-output = false\n" in out, "L5: no line of the mode in force")
    check(not WARN.search(out), "L5: a warning: %s" % WARN.findall(out))
    for f in FILES:
        check(read(d, f) == ref[f], "L5: OUTPUT/%s differs from L1's" % f)
    for p in ("source.part.tec", "trajectories-A.part.dat"):
        q = os.path.join(d, "OUTPUT", p)
        check(os.path.isdir(q) and os.listdir(q) == [], "L5: OUTPUT/%s is not the empty directory planted" % p)
    check(parts(d) == ["source.part.tec", "trajectories-A.part.dat"], "L5: temporary names %s" % parts(d))

    # L6
    d = leg_dir("leftover", None)
    mine = ("source3.part.tec", "euler2.part.tec", "trajectories-B.part.dat")
    other = ("gas-field.part.tec", "notes.part")
    for f in mine + other:
        open(os.path.join(d, "OUTPUT", f), "w").write("left by a killed run\n")
    rc, out = run(exe, d)
    check(rc == 0, "L6: exit %d" % rc)
    lines = out.splitlines()
    gone = [i for i, ln in enumerate(lines) if re.match(r"^ \[IGLOO\] 3 temporary file\(s\) .* removed$", ln)]
    first = [i for i, ln in enumerate(lines) if "Writing tec-fomat file" in ln]
    check(len(gone) == 1, "L6: %d lines of 3 temporary files removed" % len(gone))
    check(gone and first and gone[0] < first[0], "L6: the temporary files were not removed before the first write")
    check(parts(d) == sorted(other), "L6: temporary names %s, expected %s" % (parts(d), sorted(other)))
    for f in FILES:
        check(read(d, f) == ref[f], "L6: OUTPUT/%s differs from L1's" % f)

    # L7
    d = leg_dir("late", None)
    rc, out, held = run_held(exe, d, "guards of this sweep", ("source-late.part.tec", "gas-late.part.tec"))
    check(rc == 0, "L7: exit %d" % rc)
    check(held, "L7: the files were not planted while the run was going")
    lines = out.splitlines()
    gone = [i for i, ln in enumerate(lines) if re.match(r"^ \[IGLOO\] 1 temporary file\(s\) .* removed$", ln)]
    last = [i for i, ln in enumerate(lines) if "Writing tec-fomat file" in ln]
    check(len(gone) == 1, "L7: %d lines of 1 temporary file removed" % len(gone))
    check(gone and last and gone[0] > last[-1], "L7: the planted file was not removed at the end")
    check(parts(d) == ["gas-late.part.tec"], "L7: temporary names %s, expected gas-late.part.tec" % parts(d))

    # L8
    d = leg_dir("cut", "atomic-output = false")
    plant(d, False)
    rc, out = run(exe, d, fsize=LIMIT)
    check(rc == 0, "L8: exit %d" % rc)
    warned = WARN.findall(out)
    check(sorted(w[0] for w in warned) == big, "L8: warnings %s, expected one for each of %s" % (warned, big))
    for f in FILES:
        b = read(d, f)
        if f in big:
            check(b is not None and len(b) <= LIMIT and ref[f].startswith(b),
                  "L8: OUTPUT/%s is not L1's cut at most at %d bytes: %s" % (f, LIMIT, "absent" if b is None else
                                                                          "%d bytes" % len(b)))
        else:
            check(b == ref[f], "L8: OUTPUT/%s differs from L1's" % f)
    check(parts(d) == [], "L8: temporary files left: %s" % parts(d))

    # L9
    places = sorted(set(x for f in FILES for x in (len(ref[f]) // 2, len(ref[f]) - 600, len(ref[f]) - 1)
                        if x >= FSIZE_MIN))
    check(len(places) >= 6, "L9: %d limits at least %d bytes in the files of L1" % (len(places), FSIZE_MIN))
    for limit in places:
        full("L9 at %d bytes" % limit, "place-%d" % limit, limit)

    report(fails)


def report(fails):
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] atomic-output: L1-L9")
    sys.exit(0)


if __name__ == "__main__":
    main()

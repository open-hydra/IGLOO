"""Helpers of the time-accurate step cases (tests/coupling/step-*/check.py): run the driver tests/support/stepdrive,
read its step log, decode the binary population file (layout of src/lib/IGLOO_Mod_Population.f90 writePopulation)."""
import os
import re
import shutil
import struct
import subprocess

RHO, CP = 2950.0, 1250.0          # tests/common/properties.dat: constant density and c_p, enthalpy = c_p T
PI = 3.141592653589793
MU, KG, TG = 1.8e-5, 0.026, 600.0  # deck A's gas (tests/tools/make_box_case.py defaults), at rest


def tau(d):
    """Stokes drag time [s] of a parcel of diameter d in deck A's gas."""
    return RHO * d * d / (18.0 * MU)


def tau_T(d):
    """Thermal time [s] at Nu = 2 in deck A's gas."""
    return RHO * CP * d * d / (12.0 * KG)


def amp(p, z):
    """One step of the p-stage Shu-Osher row on dU/dt = -U/tau, z = dt/tau: the Taylor polynomial of exp(-z), order p."""
    s, t = 0.0, 1.0
    for j in range(p + 1):
        s += t
        t *= -z / (j + 1)
    return s


def mass(d, n):
    return n * PI / 6.0 * RHO * d ** 3


RK = {1: (1.0,), 2: (1.0, 0.5), 3: (1.0, 0.25, 2.0 / 3.0)}


def mirror_leg(p, dt, ns, x0, v0, d, n, ly, mirror_lookup=True):
    """One parcel in deck A's gas (at rest, T = T_g, Stokes drag) below a symmetry plane at y = ly, stepped with the
    p-stage rows: a stage state past the plane sees the gas of its mirror image and deposits the mirrored force; at
    the end of a step a state past the plane takes its mirror image. The gas's books follow the same rows.
    Returns the state (x, y, P_x, P_y, E), the gas's books (P_x, P_y, E) and the start totals (P_x, P_y, E)."""
    tq = tau(d)
    M = mass(d, n)
    U = [x0[0], x0[1], M * v0[0], M * v0[1], M * (CP * TG + 0.5 * (v0[0] ** 2 + v0[1] ** 2))]
    G = [0.0, 0.0, 0.0]
    P0 = (U[2], U[3], U[4])
    for _ in range(ns):
        U0, G0 = list(U), list(G)
        for c in RK[p]:
            vx, vy = U[2] / M, U[3] / M
            mir = mirror_lookup and U[1] > ly
            ax, ay = -vx / tq, -vy / tq
            alx, aly = ax, (-ay if mir else ay)
            RE = M * (vx * ax + vy * ay)
            rate = [vx, vy, M * ax, M * ay, RE]
            dep = [-M * alx, -M * aly, -RE]
            U = [U0[i] + c * (U[i] - U0[i] + dt * rate[i]) for i in range(5)]
            G = [G0[i] + c * (G[i] - G0[i] + dt * dep[i]) for i in range(3)]
        if U[1] > ly:
            U[1] = 2 * ly - U[1]
            U[3] = -U[3]
    return U, G, P0


def read_solfile(path):
    """The blocks of a BLOCK-packed Tecplot solfile (tests/tools/make_box_case.py): per block its node counts
    (I, J, K), the node coordinates along each axis of an axis-aligned box (xs, ys, zs) and the cell-centred
    variables by name, flat with i fastest."""
    names, blocks, vals, dims = None, [], [], None

    def flush():
        if dims is None:
            return
        I, J, K = dims
        nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
        it = iter(vals)
        b = {"dims": dims}
        for n in names:
            b[n] = [next(it) for _ in range(nn if n in ("X", "Y", "Z") else nc)]
        b["xs"] = b["X"][0:I]
        b["ys"] = [b["Y"][I * j] for j in range(J)]
        b["zs"] = [b["Z"][I * J * k] for k in range(K)]
        blocks.append(b)

    for ln in open(path).read().split("\n"):
        t = ln.strip()
        if t.upper().startswith("VARIABLES"):
            names = [w.strip().strip('"') for w in t.split("=", 1)[1].split(",")]
        elif t.upper().startswith("ZONE"):
            flush()
            vals = []
            kv = dict(w.split("=", 1) for w in t.replace(" ", "").split(",") if "=" in w)
            kv = {k.upper(): v for k, v in kv.items()}
            dims = (int(kv["I"]), int(kv["J"]), int(kv["K"]))
        elif t and (t[0].isdigit() or t[0] in "-+."):
            vals.extend(float(w) for w in t.split())
    flush()
    return blocks


def box_cell(blocks, x):
    """(block index from 0, i, j, k from 0) of the axis-aligned block cell holding x, y taken modulo the box's height
    (periodic y faces); None outside every block."""
    ly = blocks[0]["ys"][-1] - blocks[0]["ys"][0]
    y = blocks[0]["ys"][0] + (x[1] - blocks[0]["ys"][0]) % ly
    for ib, b in enumerate(blocks):
        idx = []
        for q, ax in zip((x[0], y, x[2]), (b["xs"], b["ys"], b["zs"])):
            if not ax[0] <= q < ax[-1]:
                break
            idx.append(max(i for i in range(len(ax) - 1) if ax[i] <= q))
        if len(idx) == 3:
            return (ib,) + tuple(idx)
    return None


def stage_gas_leg(blocks, p, dt, ns, x0, v0, T0, d, n, frozen=False):
    """One parcel on a frozen gas of cell values (gas order 1), Stokes drag and Nu = 2 heat, stepped with the p-stage
    rows: each stage takes the gas of the cell that holds its input state (y modulo the height; frozen: the cell of
    the step's start state), and the end of each step wraps y into the box. Returns the final position, velocity and
    temperature."""
    m = mass(d, 1.0)
    M = n * m
    ly = blocks[0]["ys"][-1] - blocks[0]["ys"][0]
    U = list(x0) + [M * q for q in v0] + [M * (CP * T0 + 0.5 * sum(q * q for q in v0))]
    for _ in range(ns):
        U0 = list(U)
        for c in RK[p]:
            v = [U[3 + i] / M for i in range(3)]
            T = (U[6] / M - 0.5 * sum(q * q for q in v)) / CP
            ib, i, j, k = box_cell(blocks, U0[0:3] if frozen else U[0:3])
            b = blocks[ib]
            nx, ny = b["dims"][0] - 1, b["dims"][1] - 1
            q = i + nx * (j + ny * k)
            ug = (b["U"][q], b["V"][q], b["W"][q])
            a = [18.0 * b["MIL"][q] / (RHO * d * d) * (ug[s] - v[s]) for s in range(3)]
            hdot = 2.0 * b["KL"][q] * PI * d * (b["T"][q] - T) / m
            rate = v + [M * a[s] for s in range(3)] + [M * (hdot + sum(v[s] * a[s] for s in range(3)))]
            U = [U0[s] + c * (U[s] - U0[s] + dt * rate[s]) for s in range(7)]
        U[1] = blocks[0]["ys"][0] + (U[1] - blocks[0]["ys"][0]) % ly
    v = [U[3 + i] / M for i in range(3)]
    return U[0:3], v, (U[6] / M - 0.5 * sum(q * q for q in v)) / CP


def set_gas_u(deck, nx, ny, nz, u0, u):
    """The gas velocity along x of every cell (i, j, k) (0-based) of a one-block make_box_case.py deck set to u(i, j, k)
    in its solfile.tec (each value u0 before: the generator's --ug)."""
    p = os.path.join(deck, "solfile.tec")
    L = open(p).read().split("\n")
    z0 = next(i for i, ln in enumerate(L) if ln.lstrip().startswith("Zone"))
    N = (nx + 1) * (ny + 1) * (nz + 1)
    c0 = z0 + 2 + 3 * N + nx * ny * nz          # the U block: the second cell-centred variable
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                c = c0 + i + nx * (j + ny * k)
                assert abs(float(L[c]) - u0) < 1e-12, L[c]
                L[c] = "  %.15E" % u(i, j, k)
    open(p, "w").write("\n".join(L))


def recode_face(deck, face, old, new):
    """The records of a face of a make_box_case.py deck's bc.txt (b f m n 1 code) of code old rewritten new; their
    count."""
    p = os.path.join(deck, "bc.txt")
    rows = open(p).read().split("\n")
    n = 0
    for i, r in enumerate(rows):
        w = r.split()
        if len(w) == 6 and w[0] == "1" and w[1] == str(face) and w[5] == str(old):
            rows[i] = r[:r.rindex(str(old))] + str(new)
            n += 1
    open(p, "w").write("\n".join(rows))
    return n


def run(drv, args, tag, threads=None, expect_rc=0, fails=None):
    """Run the driver in the case directory; keep its stdout, stderr and step log as OUTPUT/<tag>.{out,err,log}."""
    env = dict(os.environ)
    if threads is not None:
        env["OMP_NUM_THREADS"] = str(threads)
    p = subprocess.run([drv] + [str(a) for a in args], stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    out, err = p.stdout.decode(errors="replace"), p.stderr.decode(errors="replace")
    open(os.path.join("OUTPUT", tag + ".out"), "w").write(out)
    open(os.path.join("OUTPUT", tag + ".err"), "w").write(err)
    log = []
    if os.path.isfile(os.path.join("OUTPUT", "step-log.txt")):
        shutil.copy(os.path.join("OUTPUT", "step-log.txt"), os.path.join("OUTPUT", tag + ".log"))
        log = open(os.path.join("OUTPUT", "step-log.txt")).read().splitlines()
    if expect_rc is not None and p.returncode != expect_rc and fails is not None:
        fails.append("%s: the driver exited %d (expected %d): %s" % (tag, p.returncode, expect_rc,
                                                                     (err.strip().splitlines() or [""])[-1]))
    return p.returncode, out, err, log


def parse_log(lines):
    """The step log as a dict: START, STEP, BOOK, TAU, PARCEL, FREE, SRC, OFFERED, OFFER, POP."""
    d = {"STEP": [], "BOOK": [], "PARCEL": [], "FREE": [], "SRC": [], "OFFER": {}, "POP": {}}
    for ln in lines:
        w = ln.split()
        if not w:
            continue
        k = w[0]
        if k == "START":
            d["START"] = (int(w[1]), [float(x) for x in w[2:]])
        elif k == "STEP":
            d["STEP"].append((int(w[1]), [float(x) for x in w[2:]]))
        elif k == "BOOK":
            d["BOOK"].append([float(x) for x in w[1:]])
        elif k == "TAU":
            d["TAU"] = float(w[1])
        elif k == "PARCEL":
            m, g, ip, pid, b = (int(x) for x in w[1:6])
            r = [float(x) for x in w[6:]]
            d["PARCEL"].append(dict(m=m, g=g, slot=ip, ID=pid, block=b, x=r[0:3], v=r[3:6], T=r[6], age=r[7],
                                    d=r[8]))
        elif k == "FREE":
            d["FREE"].append(tuple(int(x) for x in w[1:5]))
        elif k == "SRC":
            d["SRC"].append((tuple(int(x) for x in w[1:5]), [float(x) for x in w[5:9]]))
        elif k == "OFFERED":
            d["OFFERED"] = [float(x) for x in w[1:]]
        elif k == "OFFER":
            tag = w[1]
            d["OFFER"][tag] = ln.split("|", 1)[1].rsplit("|", 1)[0]
        elif k == "POP":
            d["POP"][w[1]] = w[2]
    return d


def _window(b, o, path):
    """The wall window of a version-2 population file from byte o: (dict, the offset after it)."""
    if b[o:o + 8] != b"IGLOOWIN":
        raise ValueError("%s: no IGLOOWIN magic after the slots" % path)
    span, last_span = struct.unpack_from("<dd", b, o + 8)
    nf, = struct.unpack_from("<i", b, o + 24)
    o += 28
    faces = []
    for _ in range(nf):
        blk, face = struct.unpack_from("<ii", b, o)
        sh = struct.unpack_from("<4i", b, o + 8)
        o += 24
        n = sh[0] * sh[1] * sh[2] * sh[3]
        acc = list(struct.unpack_from("<%dd" % n, b, o))
        last = list(struct.unpack_from("<%dd" % n, b, o + 8 * n))
        o += 16 * n
        faces.append(dict(block=blk, face=face, shape=sh, acc=acc, last=last))
    return dict(span=span, last_span=last_span, faces=faces), o


def acc_at(face, q, m, i, j):
    """acc(q, m, i, j) of a decoded wall face (1-based, column-major as written)."""
    s = face["shape"]
    return (q - 1) + s[0] * ((m - 1) + s[1] * ((i - 1) + s[2] * (j - 1)))


def decode_window(path):
    """The wall window of a version-2 population file (decode_pop's layout, then the window): dict(span, last_span,
    faces=[dict(block, face, shape, acc, last)]); None for a version-1 file."""
    return decode_pop(path, window=True)[3]


def decode_pop(path, window=False, sites=False, records=False):
    """The binary population file: version, time, [(material, [(lastID, [slot, ...]) per group])]; a slot's off is its
    byte offset (versions 1-3: ID int32 at off, the cell (block, i, j, k) int32 at off + 4, the position real64 at
    off + 68; version 4: ID int64 at off, the cell at off + 8, the position at off + 72), offi and offx the offsets of
    its cell and position in either layout.
    Version 2's wall window after the slots is checked and skipped (window=True: returned fourth, None in version 1).
    Versions 3 and 4: a slot carries its birth record (iInj, fInj); the injection section after the slots (sites=True:
    returned fifth, after the window, as [dict(mass, momentum, energy, off, groups=[[dict(key, pending, tLast,
    nReleased, off)] per group], bases=[idBase per group], boffs=[its offset per group])] per material (version 3:
    each group's base its lastID, its offset None); None without one), then the wall window when its flag is 1
    (version 4: its parts word, 1 the sites, 2 the window, 4 the records). The totals' off: the mass real64 at off, the
    momentum at off + 8, the energy at off + 32; a site's off: its key int32 at off, pending and tLast real64 at
    off + 16 and off + 24, nReleased int32 at off + 32; a base's offset: its int64.
    Version 4's record section (parts 4) after the window (records=True: returned last, dict(parts, off, mats=[dict(
    exit=(length, check), release=(length, check), off)]) per material; None without one): per material the exit and
    the release record's length [bytes] (-1: none at the save, -2: unknown) and check (record_check), int64 each."""
    b = open(path, "rb").read()
    if b[:8] != b"IGLOOPOP":
        raise ValueError("%s: no IGLOOPOP magic" % path)
    o = 8
    ver, = struct.unpack_from("<i", b, o); o += 4
    t, = struct.unpack_from("<d", b, o); o += 8
    nmat, = struct.unpack_from("<i", b, o); o += 4
    parts = 0
    if ver == 4:
        parts, = struct.unpack_from("<i", b, o); o += 4
    mats = []
    for _ in range(nmat):
        n, = struct.unpack_from("<i", b, o); o += 4
        name = b[o:o + n].decode(); o += n
        ng, = struct.unpack_from("<i", b, o); o += 4
        groups = []
        for _ in range(ng):
            if ver == 4:
                last, ns = struct.unpack_from("<qi", b, o); o += 12
            else:
                last, ns = struct.unpack_from("<ii", b, o); o += 8
            slots = []
            for _ in range(ns):
                v = struct.unpack_from("<q4iq12d" if ver == 4 else "<5iq12d", b, o)
                w8 = 4 if ver == 4 else 0
                slots.append(dict(ID=v[0], i=list(v[1:5]), rng=v[5], time=v[6], N=v[7], M=v[8], m=v[9], d=v[10],
                                  U=list(v[11:18]), off=o, offi=o + 4 + w8, offx=o + 68 + w8))
                o += 124 + w8
                if ver in (3, 4):
                    w = struct.unpack_from("<5i", b, o)
                    slots[-1].update(iInj=list(w[:4]), fInj=w[4])
                    o += 20
            groups.append((last, slots))
        mats.append((name, groups))
    win, inj, flag = None, None, ver == 2 or (ver == 4 and parts & 2)
    if ver == 3 or (ver == 4 and parts & 1):
        if b[o:o + 8] != b"IGLOOINJ":
            raise ValueError("%s: no IGLOOINJ magic after the slots" % path)
        if ver == 3:
            flag, = struct.unpack_from("<i", b, o + 8)
            o += 4
        o += 8
        inj = []
        for name, groups in mats:
            tot = struct.unpack_from("<5d", b, o)
            at = o
            o += 40
            per, bases, boffs = [], [], []
            for last, _ in groups:
                if ver == 4:
                    base, = struct.unpack_from("<q", b, o)
                    boffs.append(o)
                    o += 8
                else:
                    base = last
                    boffs.append(None)
                bases.append(base)
                ns, = struct.unpack_from("<i", b, o)
                o += 4
                ss = []
                for _ in range(ns):
                    v = struct.unpack_from("<4i2di", b, o)
                    ss.append(dict(key=list(v[:4]), pending=v[4], tLast=v[5], nReleased=v[6], off=o))
                    o += 36
                per.append(ss)
            inj.append(dict(mass=tot[0], momentum=list(tot[1:4]), energy=tot[4], off=at, groups=per, bases=bases,
                            boffs=boffs))
    if flag:
        win, o = _window(b, o, path)
    rec = None
    if ver == 4 and parts & 4:
        if b[o:o + 8] != b"IGLOOREC":
            raise ValueError("%s: no IGLOOREC magic after the sections" % path)
        rec = dict(parts=parts, off=o, mats=[])
        o += 8
        for _ in mats:
            v = struct.unpack_from("<4q", b, o)
            rec["mats"].append(dict(exit=(v[0], v[1]), release=(v[2], v[3]), off=o))
            o += 32
    if o != len(b):
        raise ValueError("%s: %d bytes past the last slot" % (path, len(b) - o))
    out = (ver, t, mats)
    if window or sites:
        out += (win,)
    if sites:
        out += (inj,)
    if records:
        out += (rec,)
    return out


_CRC64 = []


def crc64(data):
    """CRC-64/XZ of bytes (records.f90 rec_crc64): reflected polynomial 0xC96C5795D7870F42, initial value and final xor
    all ones; crc64(b"123456789") = 0x995DC9BBDF1939FA. As a signed int64, the file's int64."""
    if not _CRC64:
        for i in range(256):
            v = i
            for _ in range(8):
                v = (v >> 1) ^ 0xC96C5795D7870F42 if v & 1 else v >> 1
            _CRC64.append(v)
    c = 0xFFFFFFFFFFFFFFFF
    for x in data:
        c = _CRC64[(c ^ x) & 0xFF] ^ (c >> 8)
    c ^= 0xFFFFFFFFFFFFFFFF
    return c - (1 << 64) if c >= 1 << 63 else c


def record_check(path, n):
    """The check a population file keeps of the record at path at length n: crc64 of the last min(n, 4096) of its
    first n bytes."""
    b = open(path, "rb").read()[:n]
    return crc64(b[max(0, n - 4096):])


def pop_records(path, fails=None, what=None):
    """decode_pop's record section of path (None without one); a file decode_pop refuses: None, its reason in fails."""
    try:
        return decode_pop(path, records=True)[3]
    except (OSError, ValueError, struct.error) as e:
        if fails is not None:
            fails.append("%s: %s" % (what or path, e))
        return None


def without_records(src, dst):
    """A version-4 population file without its record section, bit 4 of its sections word cleared: the file as IGLOO
    2.5 wrote it (version 4 with sites or an ID past int32)."""
    rec = decode_pop(src, records=True)[3]
    b = bytearray(open(src, "rb").read())
    if rec is None:
        raise ValueError("%s: no record section" % src)
    struct.pack_into("<i", b, 24, rec["parts"] & ~4)
    open(dst, "wb").write(bytes(b[:rec["off"]]))


def to_version1(src, dst):
    """A version-4 population file without sites (any wall window and record section dropped) as version 1 (int32 IDs
    and lastID, no birth records, no sections): an older IGLOO's file without a window; every ID must fit int32."""
    ver, t, mats, win, inj = decode_pop(src, sites=True)
    b = open(src, "rb").read()
    if ver != 4 or inj is not None:
        raise ValueError("%s: not a version-4 file without sites" % src)
    if any(not -2 ** 31 <= x < 2 ** 31 for _, groups in mats for gl, slots in groups
           for x in [gl] + [s["ID"] for s in slots]):
        raise ValueError("%s: an ID or lastID past int32" % src)
    out = bytearray(b"IGLOOPOP") + struct.pack("<idi", 1, t, len(mats))
    for name, groups in mats:
        out += struct.pack("<i", len(name)) + name.encode() + struct.pack("<i", len(groups))
        for glast, slots in groups:
            out += struct.pack("<ii", glast, len(slots))
            for s in slots:
                out += struct.pack("<i", s["ID"]) + b[s["off"] + 8:s["off"] + 128]
    open(dst, "wb").write(bytes(out))


def to_version3(src, dst, last=None):
    """A version-4 population file with sites rewritten as version 3 (IGLOO 2.2.0's layout: int32 IDs and lastID, the
    window flag in the injection section, no ID base), for the reader's version-3 path; every ID must fit int32.
    last: every group's lastID in the copy (a 2.2.0 group that numbered more parcels than it holds), else the file's."""
    ver, t, mats, win, inj = decode_pop(src, sites=True)
    b = open(src, "rb").read()
    if ver != 4 or inj is None or win is not None:
        raise ValueError("%s: not a version-4 file with sites and without a wall window" % src)
    if any(not -2 ** 31 <= x < 2 ** 31 for _, groups in mats for gl, slots in groups
           for x in [gl if last is None else last] + [s["ID"] for s in slots]):
        raise ValueError("%s: an ID or lastID past int32" % src)
    out = bytearray(b"IGLOOPOP") + struct.pack("<idi", 3, t, len(mats))
    for name, groups in mats:
        out += struct.pack("<i", len(name)) + name.encode() + struct.pack("<i", len(groups))
        for glast, slots in groups:
            out += struct.pack("<ii", glast if last is None else last, len(slots))
            for s in slots:
                out += struct.pack("<i", s["ID"]) + b[s["off"] + 8:s["off"] + 148]
    out += b"IGLOOINJ" + struct.pack("<i", 0)
    for mat in inj:
        out += struct.pack("<5d", mat["mass"], *(mat["momentum"] + [mat["energy"]]))
        for ss in mat["groups"]:
            out += struct.pack("<i", len(ss))
            for x in ss:
                out += struct.pack("<4i2di", *(x["key"] + [x["pending"], x["tLast"], x["nReleased"]]))
    open(dst, "wb").write(bytes(out))


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


# a step's failed write to a record (IGLOO_Mod_Step dropStep): its rows dropped, the record cut back to the bytes it
# held before the step; the file the step began removed, emptied and kept (a link, pipe or device; a removal refused),
# kept and not emptied (a device), neither removed nor emptied; a cut-back that failed (the record's length unknown)
DROPPED = re.compile(r"^ \[WARNING\] OUTPUT/(\S+): the step's rows dropped, the record cut back to the (\d+) bytes it "
                     r"held before the step$", re.M)
REMOVED = re.compile(r"^ \[WARNING\] OUTPUT/(\S+): the step's rows dropped, the file removed: the next step that "
                     r"writes the record begins it$", re.M)
EMPTIED = re.compile(r"^ \[WARNING\] OUTPUT/(\S+): the step's rows dropped, the file emptied \(kept at its path\): the "
                     r"next step that writes the record begins it$", re.M)
KEPT = re.compile(r"^ \[WARNING\] OUTPUT/(\S+): the step's rows dropped, the file kept at its path, not emptied "
                  r"\(status -?\d+\): the next step that writes the record begins it$", re.M)
NEITHER = re.compile(r"^ \[WARNING\] OUTPUT/(\S+): the step's rows dropped, the file could neither be removed nor "
                     r"emptied \(status -?\d+\): the next step that writes the record begins it$", re.M)
UNCUT = re.compile(r"^ \[WARNING\] OUTPUT/(\S+): the step's rows could not be cut off \(status -?\d+\): the "
                   r"record's length is unknown to the saves of this run$", re.M)
# a save's warning for such a record (recordsAtSave): % (record, population file)
SAVE_UNCUT = (" [WARNING] OUTPUT/%s: its length at the save is unknown (a step's failed write could not be cut off): "
              "OUTPUT/%s records none of it, and a run continued from it appends to the record as it stands")


def record_sizes(log):
    """{file: [its bytes after step 1, 2, ...]} of a step log's RECSIZE lines (stepdrive --sizes; -1: no file yet); log
    its text or its lines."""
    got = {}
    for ln in (log.splitlines() if isinstance(log, str) else log):
        w = ln.split()
        if len(w) == 4 and w[0] == "RECSIZE":
            got.setdefault(w[2], []).append((int(w[1]), int(w[3])))
    return {f: [n for _, n in sorted(v)] for f, v in got.items()}


def record_header(b):
    """The size of a record's header: a binary file's H (its int64 at byte 16), a text file's two lines."""
    if b[:8] == b"IGLOOPRT":
        return struct.unpack_from("<q", b, 16)[0]
    return b.index(b"\n", b.index(b"\n") + 1) + 1


def record_steps(ref, sizes):
    """A record written without a failure and its sizes after each step (record_sizes): (its header, [the bytes each
    step added after the header and the earlier steps' rows])."""
    h = record_header(ref)
    rows, prev = [], h
    for n in sizes:
        if n < 0:
            rows.append(b"")
            continue
        rows.append(ref[prev:n])
        prev = n
    if prev != len(ref):
        raise ValueError("the sizes end at %d bytes, the record at %d" % (prev, len(ref)))
    return ref[:h], rows


def record_under(head, rows, limits, release=False):
    """The record a run leaves when its step k may write files of up to limits[k - 1] bytes (None: no limit) and a
    failed step leaves no row of it: a step that begins the record writes its header and rows, or leaves no file; a
    later step appends its rows, or leaves the record as it was. The exit record is opened at every step, the release
    record (release) at the first and at a step with rows. (the bytes, None without a file; [(step, the bytes the
    record held before it, None for a step that was to begin it) of each step that failed])."""
    cur, failed = None, []
    for k, (r, lim) in enumerate(zip(rows, limits), 1):
        if release and k > 1 and not r:
            continue
        if cur is None:
            if lim is None or len(head) + len(r) <= lim:
                cur = head + r
            else:
                failed.append((k, None))
        elif r:
            if lim is None or len(cur) + len(r) <= lim:
                cur += r
            else:
                failed.append((k, len(cur)))
    return cur, failed


def record_whole(b, ncol=None):
    """Whether a record's bytes are its header and whole rows: binary, rows of the size its header gives; text, lines
    of ncol numbers, each ending in a line feed (a header cut short: False)."""
    try:
        h = record_header(b)
    except (ValueError, struct.error):
        return False
    if b[:8] == b"IGLOOPRT":
        r = struct.unpack_from("<q", b, 24)[0]
        return r > 0 and (len(b) - h) % r == 0
    if len(b) > h and not b.endswith(b"\n"):
        return False
    for ln in b[h:].splitlines():
        w = ln.split()
        if len(w) != ncol:
            return False
        try:
            [float(x) for x in w]
        except ValueError:
            return False
    return True

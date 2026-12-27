"""Oracles of a time-accurate run's outputs on a ballistic deck (tests/coupling/step-snapshot, step-wall*): the text
population, every parcel's straight line stepped as IGLOO steps it (one stage: x <- x + dt v), its fate (a wall
cell of the face x = LX, another face, in flight), the snapshot files (text and binary) and their comparison with a
binary population file (tests/tools/step_tools.decode_pop)."""
import math
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))
import igloo_particles as ipf  # noqa: E402

SNAP_COLS = ["X", "Y", "Z", "U", "V", "W", "T", "d_p", "N", "ID", "time"]


def read_pop(path):
    """The text population `material group x y z u v w T d N`: one dict a parcel, in file order, with its ID (from 1
    within its material and group, in file order)."""
    lines = open(path).read().split("\n")
    assert lines[0].split() == "material group x y z u v w T d N".split(), lines[0]
    out, ids = [], {}
    for ln in lines[1:]:
        w = ln.split()
        if not w:
            continue
        key = (w[0], int(w[1]))
        ids[key] = ids.get(key, 0) + 1
        f = [float(x) for x in w[2:]]
        out.append(dict(mat=w[0], g=int(w[1]), ID=ids[key], x=f[0:3], v=f[3:6], T=f[6], d=f[7], N=f[8]))
    return out


def alternating(dt, dt2, nsteps, s0=0):
    """The step lengths of global steps s0 + 1 .. s0 + nsteps: dt at odd, dt2 at even ones (stepdrive out)."""
    return [dt if (s0 + s) % 2 == 1 else dt2 for s in range(1, nsteps + 1)]


def step(parcels, dt, nsteps, box, h, wall_axis=0):
    """Every parcel stepped nsteps times (dt: one step length, or a list of nsteps of them); per parcel: 'ends' (its
    position after each step while in flight, index 0 the start), 'fate' ('flight', or ('wall' | 'face', step,
    crossing point, (j, k) of the wall cell or the face)). The wall is the plane x = box[0]; a chord leaving the box
    ends at the first plane it crosses."""
    dts = list(dt) if isinstance(dt, (list, tuple)) else [dt] * nsteps
    for p in parcels:
        x = list(p["x"])
        p["ends"] = [tuple(x)]
        p["fate"] = "flight"
        for s in range(1, nsteps + 1):
            x0 = list(x)
            x = [x[i] + dts[s - 1] * p["v"][i] for i in range(3)]
            out = []
            for i in range(3):
                if x[i] < 0.0:
                    out.append(((0.0 - x0[i]) / (x[i] - x0[i]), i, 0))
                elif x[i] > box[i]:
                    out.append(((box[i] - x0[i]) / (x[i] - x0[i]), i, 1))
            if out:
                t, i, side = min(out)
                xc = [x0[q] + t * (x[q] - x0[q]) for q in range(3)]
                if i == wall_axis and side == 1:
                    p["fate"] = ("wall", s, xc, (int(xc[1] // h) + 1, int(xc[2] // h) + 1))
                else:
                    p["fate"] = ("face", s, xc, (i, side))
                break
            p["ends"].append(tuple(x))
    return parcels


def out_times(path):
    """The outputs of a stepdrive out run from its step log: [(global step, time, tag)] in the order written."""
    out = []
    for ln in open(path).read().splitlines():
        if ln.startswith("OUT "):
            w = ln.split("|")
            head = w[0].split()
            out.append((int(head[1]), float(head[2]), w[1]))
    return out


def live_at(parcels, s):
    """The parcels in flight after step s, each with its position then."""
    out = []
    for p in parcels:
        if p["fate"] != "flight" and p["fate"][1] <= s:
            continue
        out.append((p, p["ends"][s]))
    return out


def half_unit(tok):
    """Half a unit in the last printed digit of a text number (F, E, ES descriptors)."""
    m = re.fullmatch(r"-?(\d*)\.(\d+)(?:[EeDd]([+-]?\d+))?", tok.strip())
    if not m:
        return 0.0
    e = int(m.group(3)) if m.group(3) else 0
    return 0.5 * 10.0 ** (e - len(m.group(2)))


def read_snapshot_text(path):
    """A text snapshot file: (names, {group: [row tokens, ...]}), rows split by the layout's widths (the ID column 20
    characters, or 8 in a file of IGLOO 2.3, from the row's length)."""
    lines = open(path).read().split("\n")
    names = re.findall(r'"([^"]*)"', lines[0])
    groups, g = {}, None
    for ln in lines[1:]:
        if not ln:
            continue
        m = re.fullmatch(r'Zone T="Mat (\S+) Group\s*(\d+)"', ln)
        if m:
            g = int(m.group(2))
            groups[g] = []
            continue
        idw = len(ln) - (12 * 7 + 13 + 13 + 16)
        if idw not in (8, 20):
            raise ValueError("%s: a row of %d characters, no layout of the file has it" % (path, len(ln)))
        widths = [12] * 7 + [13, 13, idw, 16]
        toks, pos = [], 0
        for w in widths:
            toks.append(ln[pos:pos + w])
            pos += w
        if pos != len(ln):
            raise ValueError("%s: a row of %d characters, the layout has %d" % (path, len(ln), pos))
        groups.setdefault(g, []).append(toks)
    return names, groups


def read_snapshot_bin(path):
    """A binary snapshot file: (header, {group: [row dict, ...]}) in file order."""
    head, rows = ipf.read(path)
    groups = {}
    for r in rows:
        groups.setdefault(int(r["group"]), []).append({n: r[n] for n in rows.dtype.names})
    return head, groups


def pop_live(mats, mat, cp, hoff=0.0):
    """The parcels in flight of material mat in a decoded binary population: {group: [(slot, dict), ...]} in slot
    order, with x, v = P/M, T = (E/M - |v|^2/2 - hOff)/c_p, d, N, ID, time."""
    out = {}
    for name, groups in mats:
        if name != mat:
            continue
        for g, (_, slots) in enumerate(groups, 1):
            out[g] = []
            for k, sl in enumerate(slots, 1):
                if sl["time"] < 0.0:
                    continue
                U, M = sl["U"], sl["M"]
                v = [U[3] / M, U[4] / M, U[5] / M]
                T = (U[6] / M - 0.5 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) - hoff) / cp
                out[g].append((k, dict(x=U[0:3], v=v, T=T, d=sl["d"], N=sl["N"], ID=sl["ID"], time=sl["time"])))
    return out


def values(d):
    return list(d["x"]) + list(d["v"]) + [d["T"], d["d"], d["N"], float(d["ID"]), d["time"]]


def compare_text(groups, ref, label, rel_extra=1.0e-12):
    """Text snapshot rows against reference rows {group: [dict]} (same groups, same order): each value within half a
    unit of its last printed digit (plus rel_extra of it). Returns failure strings."""
    fails = []
    if sorted(groups) != sorted(ref):
        return ["%s: groups %r, expected %r" % (label, sorted(groups), sorted(ref))]
    for g in ref:
        rows, want = groups[g], ref[g]
        if len(rows) != len(want):
            fails.append("%s group %d: %d rows, expected %d" % (label, g, len(rows), len(want)))
            continue
        for toks, w in zip(rows, want):
            for name, tok, val in zip(SNAP_COLS, toks, values(w)):
                got = float(tok)
                if abs(got - val) > half_unit(tok) + rel_extra * abs(val):
                    fails.append("%s group %d ID %s: %s %s, expected %.17g" % (label, g, toks[9].strip(), name,
                                                                              tok.strip(), val))
    return fails


def erosion_constants(ini):
    """[IGLOO-Erosion] of an input.ini written as tests/erosion/wall-laws/input.ini: the model of each material (in
    the phase file's order), material 1's Oka constants, material 2's Neilson-Gilchrist ones, the wall density."""
    import configparser
    cfg = configparser.ConfigParser(inline_comment_prefixes=(";",))
    cfg.optionxform = str
    cfg.read(ini)
    E = "IGLOO-Erosion"

    def f(k):
        return [float(x) for x in cfg.get(E, k).split()]

    def form(k):
        return f(k)[0] if cfg.has_option(E, k) else f(k + "-s")[0] * f("Hv")[0] ** f(k + "-q")[0]

    oka = dict(hv=f("Hv")[0], a=f("a")[0], b=f("b")[0], K=f("K")[0], k1=f("k1")[0], k2=form("k2"), k3=f("k3")[0],
               n1=form("n1"), n2=form("n2"), vref=f("v-ref")[0], dref=f("D-ref")[0])
    ng = dict(phi=f("phi")[1], eps=f("epsilon")[1], k=f("k")[1], n=f("n")[1])
    return cfg.get(E, "model").split(), oka, ng, float(cfg.get(E, "wall-density"))


def erosion_ratio(model, v, alpha, d, oka, ng, rhow):
    """The wall mass eroded per unit mass of particles [kg/kg]: Oka et al. (2005), Neilson and Gilchrist (1968), as
    tests/erosion/wall-laws/check.py writes them."""
    if model.lower() == "oka":
        s = math.sin(alpha)
        if not (s > 0.0 and v > 0.0):
            return 0.0
        g = s ** oka["n1"] * (1.0 + oka["hv"] * (1.0 - s)) ** oka["n2"]
        e90 = oka["K"] * (oka["a"] * oka["hv"]) ** (oka["k1"] * oka["b"]) * (v / oka["vref"]) ** oka["k2"] * \
            (d / oka["dref"]) ** oka["k3"]
        return 1.0e-9 * rhow * g * e90
    if model.lower() == "neilson-gilchrist":
        a0 = math.pi / (2.0 * ng["n"])
        cut = v * v * math.cos(alpha) ** 2 * (math.sin(ng["n"] * alpha) if alpha < a0 else 1.0) / (2.0 * ng["phi"])
        vn = v * math.sin(alpha) - ng["k"]
        return cut + (vn * vn / (2.0 * ng["eps"]) if vn > 0.0 else 0.0)
    return 0.0


def parcel_mass(p, rho):
    return p["N"] * (math.pi / 6.0 * rho[p["mat"]] * p["d"] ** 3)


def window_span(dt, n):
    """The duration of a window of n steps of dt as the run sums it (from 0, one dt a step); dt a list: its steps."""
    s = 0.0
    for x in (dt if isinstance(dt, (list, tuple)) else [dt] * n):
        s += x
    return s


def expected_wall(parcels, first, last, dt, mats, models, rho, consts, area, span=None):
    """The wall file of the window of steps first..last (fates of step()): {(j, k): {g-<mat>, g-ero, rdot}} over the
    cells some parcel hits in it, and the window's duration (span: given, or the sum of its steps: last - first + 1
    steps of dt, or steps first..last of the list dt)."""
    oka, ng, rhow = consts
    if span is None:
        span = window_span(dt[first - 1:last] if isinstance(dt, (list, tuple)) else dt, last - first + 1)
    sums = {}
    for p in parcels:
        if p["fate"] == "flight" or p["fate"][0] != "wall" or not first <= p["fate"][1] <= last:
            continue
        vm = math.sqrt(sum(c * c for c in p["v"]))
        alpha = math.asin(min(1.0, abs(p["v"][0]) / vm))
        M = parcel_mass(p, rho)
        E = erosion_ratio(models[mats.index(p["mat"])], vm, alpha, p["d"], oka, ng, rhow)
        acc = sums.setdefault(p["fate"][3], {m: [0.0, 0.0] for m in mats})
        acc[p["mat"]][0] += M * E
        acc[p["mat"]][1] += M
    exp = {}
    for cell, acc in sums.items():
        e = {"g-" + m: (acc[m][1] / span) / area for m in mats}
        ero = sum(acc[m][0] / span for m in mats)
        e["g-ero"] = ero / area
        e["rdot"] = ero / (area * rhow)
        exp[cell] = e
    return exp, span


def compare_wall(zone, exp, names, ny, nz, label, rel=1.0e-12):
    """The cell values of a wall.tec zone (tests/tools/walltec.read) against exp: relative rel where a parcel hits,
    exactly 0 elsewhere. Returns failure strings."""
    fails = []
    for name in names:
        vals = zone["cells"][name]
        for k in range(nz):
            for j in range(ny):
                got, cell = vals[j + ny * k], (j + 1, k + 1)
                want = exp.get(cell, {}).get(name, 0.0)
                if want == 0.0:
                    if got != 0.0:
                        fails.append("%s %s cell %r: %r, expected 0" % (label, name, cell, got))
                elif abs(got - want) > rel * abs(want):
                    fails.append("%s %s cell %r: %r, expected %r (%.2e relative)" % (label, name, cell, got, want,
                                                                                    abs(got - want) / abs(want)))
    return fails

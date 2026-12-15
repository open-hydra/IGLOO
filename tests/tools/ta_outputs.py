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
    """A text snapshot file: (names, {group: [row tokens, ...]}), rows split by the layout's fixed widths."""
    widths = [12] * 7 + [13, 13, 8, 16]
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

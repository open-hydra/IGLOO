#!/usr/bin/env python3
"""Compare the particle files of two IGLOO OUTPUT directories (a one-rank run and a block-mode run), by IGLOO's rules.

    rank_compare.py <OUTPUT-A> <OUTPUT-B> [--tol T] [--files REGEX] [--pop]

Files: every file of A whose name matches REGEX (default: the particle streams, `<prefix>trajectories-`, `outloc-`,
`scatter-`, `snapshot-`, `planes-`, `injection-`, `.dat` or `.bin`); B must hold the same names. --pop adds the
binary population files `*popout*.bin` (step_tools.decode_pop). One `[PASS]`/`[FAIL]` line per file; exit 1 if any
file fails or none matched. Whatever REGEX: a file of A or B named `<...>.rank<r>.<ext>` (a rank's shard: block mode
merges every particle stream into the one-rank name) fails on a line of its own; the test drivers' own logs
(`step-log`, `pin-dump`, `ring`) are not shards.

Rules.
- Trajectories (text): a zone of segment s > 0 (`... parent <p> segment <s>[ image <k>]`) whose title without the
  segment equals the previous zone's continues that zone (its rows appended: the image went on across a hand-over);
  any other zone starts a new one (a segment > 0 can open a new image, a 201 wrap on that rank). Zones are keyed by
  the title without the segment (material, group, ID, parent, image); the key lists must be equal, in order, and
  each zone's rows equal in order.
- Every other text stream: per zone title, the rows are keyed by (ID[, time][, plane]); within a key the file order
  is kept (a parcel's rows in time order); the multisets of keys must be equal, and the rows of each key equal in
  order.
- Snapshots (text and binary): one row per parcel, so each key must hold one row in each file (a key with two rows
  fails as a parcel held twice, a key of A absent from B as a parcel lost, each on its line), then the row counts and
  every row as above. The one-rank file is in slot order and the merged one in (group, ID) order: only keys compare.
- Binary particle files (scripts/igloo_particles.read): the rows keyed as the text files' (group, parent, image for
  a trajectory); a binary trajectory has no segments (its rows are the parcel's in order).
- Population files (--pop): the file's version and time; lastID per group; the live slots (time >= 0) keyed by
  (material, group, ID), every word, the birth record too (versions 3, 4); the injection section (with sites): each
  material's released totals, each group's ID base and site count, each site's face cell, pending mass, last release
  and count, in site order. A wall window (version 2, or 4 with one) is not compared here (the wall gate,
  tests/coupling/ta-rank-wall, compares it by its own rule).
- Values: without --tol every float compares by its 64 bits (so -0.0 differs from 0.0) and every integer exactly;
  with --tol T a float column compares as |a - b| <= T * S_col, S_col the largest |value| of that column over both
  files, finite values only (a column of zeros compares exactly; equal values, infinities included, pass; a NaN passes only against the
  same NaN bits, an infinity only against itself), integers (ID, bc, plane, group, parent, image, dir) exactly. --tol never forgives a key or a count.
"""
import math
import os
import re
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import datcols  # noqa: E402

STREAMS = r'(trajectories|outloc|scatter|snapshot|planes|injection)-[^/]*\.(dat|bin)$'
SHARD = re.compile(r'\.rank\d+\.[^.]+$')
DRIVER_LOGS = re.compile(r'^(step-log|pin-dump|ring)\.rank\d+\.txt$')
SEG = re.compile(r'^(.*?) segment (\d+)((?: image \d+)?)$')
INTCOLS = {'ID', 'bc', 'plane', 'group', 'parent', 'image', 'dir'}


def bits(x):
    return struct.unpack('<q', struct.pack('<d', x))[0]


class Cmp:
    """Value comparison under the rule of the run (exact bits, or T times the column's scale)."""
    def __init__(self, tol):
        self.tol, self.scale = tol, {}

    def scan(self, col, v):
        if isinstance(v, float) and self.tol is not None and math.isfinite(v):
            self.scale[col] = max(self.scale.get(col, 0.0), abs(v))

    def same(self, col, a, b):
        if col in INTCOLS or isinstance(a, int) or isinstance(b, int):
            return a == b and type(a) is type(b)
        if self.tol is None:
            return bits(a) == bits(b)
        if a == b or not (math.isfinite(a) and math.isfinite(b)):
            return a == b or bits(a) == bits(b)
        return abs(a - b) <= self.tol * self.scale.get(col, 0.0)


def split_title(t):
    """(title without the segment, segment) of a trajectory zone title."""
    m = SEG.match(t)
    return (m.group(1) + m.group(3), int(m.group(2))) if m else (t, 0)


def text_units(path, traj):
    """[(key, [row dict, ...])] of a text particle file: a trajectory's joined zones, or every other stream's rows."""
    zs = datcols.zones(path)
    out = []
    if traj:
        prev_key, prev_seg = None, None
        for z in zs:
            key, seg = split_title(z['title'])
            if z['I'] is not None and z['I'] != len(z['rows']):
                raise ValueError('zone %s holds %d rows, its I= says %d' % (z['title'], len(z['rows']), z['I']))
            if key == prev_key and seg > prev_seg:
                out[-1][1].extend(z['rows'])
            else:
                out.append((key, list(z['rows'])))
            prev_key, prev_seg = key, seg
        return out
    units = {}
    for z in zs:
        for r in z['rows']:
            k = (z['title'], r.get('ID'), r.get('time'), r.get('plane'))
            units.setdefault(k, []).append(r)
    return sorted(units.items(), key=lambda kv: (kv[0][0], -1 if kv[0][1] is None else kv[0][1],
                                                 float('-inf') if kv[0][2] is None else kv[0][2],
                                                 -1 if kv[0][3] is None else kv[0][3]))


def bin_units(path):
    import importlib.util
    spec = importlib.util.spec_from_file_location('igloo_particles',
                                                  os.path.join(HERE, '..', '..', 'scripts', 'igloo_particles.py'))
    ip = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ip)
    head, rows = ip.read(path)
    names = list(rows.dtype.names)
    units = {}
    for r in rows:
        d = {n: (int(r[n]) if rows.dtype[n].kind == 'i' else float(r[n])) for n in names}
        k = tuple(d.get(n) for n in ('group', 'parent', 'image', 'ID', 'time', 'plane'))
        units.setdefault(k, []).append(d)
    return sorted(units.items(), key=lambda kv: tuple(x if x is not None else -1 for x in kv[0]))


def pop_units(path):
    import step_tools
    ver, t, mats, win, inj = step_tools.decode_pop(path, sites=True)
    out = [(('version',), [{'version': ver}]), (('time',), [{'time': t}])]
    for name, groups in mats:
        for g, (last, slots) in enumerate(groups, 1):
            out.append(((name, g, 'lastID'), [{'lastID': last}]))
            for s in sorted((s for s in slots if s['time'] >= 0.0), key=lambda s: s['ID']):
                row = {'i%d' % c: v for c, v in enumerate(s['i'])}
                row.update({'rng': s['rng'], 'time': s['time'], 'N': s['N'], 'M': s['M'], 'm': s['m'], 'd': s['d']})
                row.update({'U%d' % c: v for c, v in enumerate(s['U'])})
                if 'iInj' in s:
                    row.update({'iInj%d' % c: v for c, v in enumerate(s['iInj'])})
                    row['fInj'] = s['fInj']
                out.append(((name, g, s['ID']), [row]))
    for (name, _), mat in zip(mats, inj or []):
        out.append(((name, 'released'), [{'mass': mat['mass'], 'P0': mat['momentum'][0], 'P1': mat['momentum'][1],
                                          'P2': mat['momentum'][2], 'energy': mat['energy']}]))
        for g, (ss, base) in enumerate(zip(mat['groups'], mat['bases']), 1):
            out.append(((name, g, 'sites'), [{'base': base, 'nsite': len(ss)}]))
            for k, x in enumerate(ss, 1):
                row = {'key%d' % c: v for c, v in enumerate(x['key'])}
                row.update({'pending': x['pending'], 'tLast': x['tLast'], 'nReleased': x['nReleased']})
                out.append(((name, g, 'site', k), [row]))
    return out


def shards(d):
    """The files of directory d named as a rank's shard (the drivers' logs excepted)."""
    return sorted(f for f in os.listdir(d) if SHARD.search(f) and not DRIVER_LOGS.match(f))


def once(ua, ub):
    """None if every key holds one row in each file and the key sets are equal, else the first difference."""
    for u, side in ((ua, 'A'), (ub, 'B')):
        for k, rows in u:
            if len(rows) != 1:
                return 'key %s: %d rows in %s (a parcel held twice)' % (k, len(rows), side)
    sa, sb = set(k for k, _ in ua), set(k for k, _ in ub)
    if sa - sb:
        return 'key %s of A missing from B (a parcel lost); %d rows vs %d' % (sorted(map(str, sa - sb))[0], len(ua),
                                                                             len(ub))
    if sb - sa:
        return 'key %s of B not in A (a parcel more); %d rows vs %d' % (sorted(map(str, sb - sa))[0], len(ua), len(ub))
    return None


def compare(ua, ub, tol, unique=False):
    """None if equal under the rule, else the first difference (unique: each key one row, once())."""
    if unique:
        why = once(ua, ub)
        if why:
            return why
    c = Cmp(tol)
    for u in (ua, ub):
        for _, rows in u:
            for r in rows:
                for k, v in r.items():
                    c.scan(k, v)
    ka, kb = [k for k, _ in ua], [k for k, _ in ub]
    if ka != kb:
        sa, sb = set(ka), set(kb)
        if sa != sb:
            only = sorted(map(str, sa - sb))[:2] + sorted(map(str, sb - sa))[:2]
            return 'keys differ (%d vs %d; e.g. %s)' % (len(ka), len(kb), '; '.join(only))
        return 'the same keys in another order or count'
    n = 0
    for (k, ra), (_, rb) in zip(ua, ub):
        if len(ra) != len(rb):
            return 'key %s: %d rows vs %d' % (k, len(ra), len(rb))
        for x, y in zip(ra, rb):
            n += 1
            if set(x) != set(y):
                return 'key %s: columns differ' % (k,)
            for col in x:
                if not c.same(col, x[col], y[col]):
                    return 'key %s, column %s: %r vs %r' % (k, col, x[col], y[col])
    return None


def units_of(path, name):
    if 'popout' in name and name.endswith('.bin'):
        return pop_units(path)
    if name.endswith('.bin'):
        return bin_units(path)
    return text_units(path, 'trajectories-' in name)


def main(argv):
    args, tol, regex, pop = [], None, STREAMS, False
    i = 0
    while i < len(argv):
        if argv[i] == '--tol':
            tol = float(argv[i + 1]); i += 2
        elif argv[i] == '--files':
            regex = argv[i + 1]; i += 2
        elif argv[i] == '--pop':
            pop = True; i += 1
        else:
            args.append(argv[i]); i += 1
    if len(args) != 2:
        print(__doc__.split('\n\n')[1]); return 2
    a, b = args
    rx = re.compile(regex)
    na = sorted(f for f in os.listdir(a) if rx.search(f) or (pop and re.search(r'popout.*\.bin$', f)))
    nb = sorted(f for f in os.listdir(b) if rx.search(f) or (pop and re.search(r'popout.*\.bin$', f)))
    fails = 0
    for d in (a, b):
        for f in shards(d):
            print('[FAIL] %s: a rank\'s shard left in %s (block mode merges it into the one-rank name)' % (f, d))
            fails += 1
    if not na:
        print('[FAIL] no file of %s matches %s' % (a, regex)); return 1
    for f in sorted(set(na) | set(nb)):
        if f not in na or f not in nb:
            print('[FAIL] %s: in %s only' % (f, a if f in na else b)); fails += 1; continue
        try:
            ua, ub = units_of(os.path.join(a, f), f), units_of(os.path.join(b, f), f)
            why = compare(ua, ub, tol, unique='snapshot-' in f)
        except (ValueError, OSError) as e:
            why = str(e)
        if why:
            print('[FAIL] %s: %s' % (f, why)); fails += 1
        else:
            print('[PASS] %s: %d keys, %d rows%s' % (f, len(ua), sum(len(r) for _, r in ua),
                                                    '' if tol is None else ' (tol %g of each column\'s scale)' % tol))
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))

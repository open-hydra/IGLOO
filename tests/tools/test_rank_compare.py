#!/usr/bin/env python3
"""rank_compare.py on fake OUTPUT directories written here (no solver run): GREEN on a one-rank file set against its
block-mode form (trajectory zones split into segments, rows of other streams and of a binary exit file in another
order, the population with other slots; a version-4 population with sites; a snapshot in slot order against its
(group, ID) merge), then each planted RED, the snapshot's each on its message. Needs rank_compare.py, datcols.py and step_tools.py
beside it and ../../scripts/igloo_particles.py (the tree's layout)."""
import os, shutil, struct, subprocess, sys, tempfile
H = os.path.dirname(os.path.abspath(__file__))
RC = os.path.join(H, 'rank_compare.py')
VARS = ' variables="X","Y","Z","U","V","W","T","d<sub>p","m<sub>p","ID"\n'
ZL = 'ZONE T="Mat A Group  1 ID %d parent 0%s", I=%d, ZONETYPE=ORDERED, DATAPACKING=POINT\n'
def row(x, i, t=600.0):
    return '%12.6f %12.6f %12.6f %12.6f %12.6f %12.6f %12.6f %8.1E %8.1E %8d\n' % (x, 0.005, 0.005, 10.0, 0.0, 0.0, t,
                                                                                    1e-5, 2e-12, i)
def traj(parts):
    """parts: [(ID, [(segment-or-None, nrows[, image])])]"""
    s = VARS
    for i, segs in parts:
        x = 0.0
        for z in segs:
            seg, n, img = (z + (0,))[:3]
            s += ZL % (i, ('' if seg is None else ' segment %d' % seg) + (' image %d' % img if img else ''), n)
            for _ in range(n):
                s += row(x, i); x += 0.01
    return s
EXV = ' variables="X","Y","Z","T","|u<sub>p</sub>|","<greek>a</greek>","mdot","Af","ID"\n'
def outloc(ids, neg0=False):
    s = EXV + 'Zone T="Mat A Group  1"\n'
    for i in ids:
        z = '   -0.000000' if (neg0 and i == ids[0]) else '    0.000000'
        s += '    0.150000    0.005000%s  600.000000    9.999968    0.000001 0.618182E-03 0.100000E-03 %7d\n' % (z, i)
    return s
def pop(slots):
    """the binary population file of one material, one group: slots [(ID, time)]"""
    b = b'IGLOOPOP' + struct.pack('<id', 1, 0.5) + struct.pack('<i', 1) + struct.pack('<i', 1) + b'A'
    b += struct.pack('<i', 1) + struct.pack('<ii', 3, len(slots))
    for i, t in slots:
        b += struct.pack('<5iq12d', i, 1, 2, 3, 4, 7 * i, t, 1.0, 2.0, 3.0, 4.0, *([0.1 * i] * 7))
    return b
def pop4(slots, sites, base=0, total=1.5e-6):
    """a version-4 population file with sites of one material, one group: slots [(ID, time, iInj(1:4))], sites
    [(key(1:4), pending, tLast, nReleased)]"""
    b = b'IGLOOPOP' + struct.pack('<idii', 4, 0.5, 1, 1) + struct.pack('<i', 1) + b'A'
    b += struct.pack('<i', 1) + struct.pack('<qi', 7, len(slots))
    for i, t, inj in slots:
        b += struct.pack('<q4iq12d5i', i, 1, 2, 3, 4, 7 * i, t, 1.0, 2.0, 3.0, 4.0, *([0.1 * i] * 7), *inj, 1)
    b += b'IGLOOINJ' + struct.pack('<5d', total, 1e-5, 0.0, 0.0, 0.9)
    b += struct.pack('<qi', base, len(sites))
    for key, p, tl, n in sites:
        b += struct.pack('<4i2di', *key, p, tl, n)
    return b
def binout(rows):
    """a binary exit file (scripts/igloo_particles.py's layout, stream 2): columns group, X, ID; rows [(g, x, id)]"""
    cols = [('group', '<i8', 'I4'), ('X', '<f8', 'F12.6'), ('ID', '<i8', 'I8')]
    mat, var, zone = b'A', b' variables="X","ID"', b''
    h = 56 + 32 * len(cols) + len(mat) + len(var) + len(zone)
    h += -h % 8
    b = b'IGLOOPRT' + struct.pack('<ii', 1, 2) + struct.pack('<qq', h, 8 * len(cols))
    b += struct.pack('<6i', len(cols), 1, len(mat), len(var), len(zone), 0)
    for n, t, e in cols:
        b += n.ljust(16).encode() + t.ljust(8).encode() + e.ljust(8).encode()
    b += mat + var + zone
    b += bytes(h - len(b))
    for g, x, i in rows:
        b += struct.pack('<qdq', g, x, i)
    return b
def write(d, files):
    os.makedirs(d)
    for n, txt in files.items():
        open(os.path.join(d, n), 'wb' if isinstance(txt, bytes) else 'w').write(txt)
def run(a, b, *opt):
    r = subprocess.run([sys.executable, RC, a, b] + list(opt), stdout=subprocess.PIPE, universal_newlines=True)
    return r.returncode, r.stdout.strip()
root = tempfile.mkdtemp(dir=os.environ.get('TMPDIR'))
one = {'trajectories-A.dat': traj([(1, [(None, 4)]), (2, [(None, 3)]), (3, [(None, 2), (None, 3, 1), (None, 2, 2)])]), 'outloc-A.dat': outloc([1, 2, 3]),
       'popout.bin': pop([(1, 0.5), (2, -1.0), (3, 0.5)]), 'outloc-A.bin': binout([(1, 0.15, 1), (1, 0.25, 2)])}
blk = {'trajectories-A.dat': traj([(1, [(0, 2), (1, 2)]), (2, [(None, 3)]),
                                   (3, [(0, 2), (0, 1, 1), (1, 2, 1), (1, 2, 2)])]), 'outloc-A.dat': outloc([3, 1, 2]),
       'popout.bin': pop([(3, 0.5), (1, 0.5)]), 'outloc-A.bin': binout([(1, 0.25, 2), (1, 0.15, 1)])}
write(os.path.join(root, 'one'), one); write(os.path.join(root, 'blk'), blk)
A, B = os.path.join(root, 'one'), os.path.join(root, 'blk')
cases = [('GREEN: segments joined (one image continued, one opened on the receiver), rows reordered (text and '
          'binary), free slots ignored', B, [], 0)]
def variant(name, change):
    d = os.path.join(root, name); files = dict(blk); files.update(change); write(d, files); return d
T3 = (3, [(0, 2), (0, 1, 1), (1, 2, 1), (1, 2, 2)])
cases.append(('RED: a segment missing', variant('miss', {'trajectories-A.dat': traj([(1, [(0, 2)]), (2, [(None, 3)]), T3])}), [], 1))
cases.append(('RED: a continued image titled image 0 on the receiver', variant('img0', {'trajectories-A.dat': traj(
    [(1, [(0, 2), (1, 2)]), (2, [(None, 3)]), (3, [(0, 2), (0, 1, 1), (1, 2, 0), (1, 2, 1)])])}), [], 1))
t = traj([(1, [(0, 2), (1, 2)]), (2, [(None, 3)]), T3]).replace('  600.000000', '  600.000001', 1)
cases.append(('RED: one value 1e-6 off (exact rule)', variant('ulp', {'trajectories-A.dat': t}), [], 1))
cases.append(('GREEN: the same with --tol 1e-8 (T scale 600)', os.path.join(root, 'ulp'), ['--tol', '1e-8'], 0))
cases.append(('RED: the same with --tol 1e-12', os.path.join(root, 'ulp'), ['--tol', '1e-12'], 1))
cases.append(('RED: -0.0 for 0.0 (exact rule: bits)', variant('neg0', {'outloc-A.dat': outloc([3, 1, 2], neg0=True)}), [], 1))
cases.append(('RED: an exit record lost', variant('lost', {'outloc-A.dat': outloc([3, 1])}), [], 1))
cases.append(('RED: an exit record twice', variant('twice', {'outloc-A.dat': outloc([3, 1, 2, 2])}), [], 1))
cases.append(('RED: a binary exit row lost', variant('binlost', {'outloc-A.bin': binout([(1, 0.25, 2)])}), [], 1))
cases.append(('RED: a binary exit value 1 ulp off', variant('binulp', {'outloc-A.bin': binout([(1, 0.25, 2), (1, 0.15000000000000002, 1)])}), [], 1))
cases.append(('RED: a live population slot lost', variant('pop', {'popout.bin': pop([(3, 0.5)])}), ['--pop'], 1))
cases.append(('GREEN: the population with --pop', B, ['--pop'], 0))
S2 = [([1, 1, 1, 1], 3e-7, 0.4, 5), ([1, 1, 1, 2], 0.0, 0.45, 4)]
one4, blk4 = os.path.join(root, 'one4'), os.path.join(root, 'blk4')
write(one4, {'popout.bin': pop4([(1, 0.5, [1, 1, 1, 1]), (2, -1.0, [0, 0, 0, 0]), (3, 0.5, [1, 1, 1, 2])], S2)})
write(blk4, {'popout.bin': pop4([(3, 0.5, [1, 1, 1, 2]), (1, 0.5, [1, 1, 1, 1])], S2)})
def v4(name, slots, sites, **kw):
    d = os.path.join(root, name); write(d, {'popout.bin': pop4(slots, sites, **kw)}); return d
L4 = [(3, 0.5, [1, 1, 1, 2]), (1, 0.5, [1, 1, 1, 1])]
cases4 = [('GREEN: version 4 with --pop (free slot dropped, slots reordered, sites equal)', blk4, 0),
          ('RED: a birth record zeroed', v4('inj0', [(3, 0.5, [0, 0, 0, 0]), (1, 0.5, [1, 1, 1, 1])], S2), 1),
          ('RED: a site count off by one', v4('nrel', L4, [S2[0], ([1, 1, 1, 2], 0.0, 0.45, 5)]), 1),
          ('RED: a pending mass 1 ulp off', v4('pend', L4, [([1, 1, 1, 1], 3.0000000000000004e-7, 0.4, 5), S2[1]]), 1),
          ('RED: the ID base differs', v4('base', L4, S2, base=1), 1),
          ('RED: the released mass differs', v4('tot', L4, S2, total=1.6e-6), 1),
          ('RED: a site missing', v4('site', L4, S2[:1]), 1)]
for what, d, want in cases4:
    rc, out = run(one4, d, '--pop')
    cases.append((what, None, (rc, out), want))
cases.append(('GREEN: --files restricts to outloc', os.path.join(root, 'miss'), ['--files', r'outloc-.*\.dat$'], 0))
cases.append(('RED: no file matches', B, ['--files', r'nothing$'], 1))
SNV = ' variables="X","Y","Z","U","V","W","T","d<sub>p","N","ID","time"\n'
def snap(ids, g2=()):
    """a text snapshot, two zones: group 1 holds ids, group 2 holds g2"""
    s = SNV
    for g, zs in ((1, ids), (2, g2)):
        s += 'Zone T="Mat A Group%3d"\n' % g
        for i in zs:
            s += '%14.6E %14.6E %14.6E %14.6E %14.6E %14.6E %14.6E %14.6E %14.6E %8d %14.6E\n' % (
                0.01 * i, 0.005, 0.005, 10.0 + i, 0.0, 0.0, 600.0, 1e-5, 3.0, i, 0.25)
    return s
s1, sb = os.path.join(root, 's1'), os.path.join(root, 'sb')
write(s1, {'snapshot-A.dat': snap([3, 1, 2], [7])})
write(sb, {'snapshot-A.dat': snap([1, 2, 3], [7]), 'step-log.rank0.txt': 'x\n', 'pin-dump.rank1.txt': 'x\n'})
def vs(name, files):
    d = os.path.join(root, name); write(d, files); return d
msg = [('GREEN: a snapshot in slot order against its (group, ID) merge; the drivers\' rank logs are not shards', sb, 0,
        '[PASS] snapshot-A.dat: 4 keys, 4 rows'),
       ('RED: a parcel held twice in the snapshot', vs('stwice', {'snapshot-A.dat': snap([1, 2, 2, 3], [7])}), 1,
        'a parcel held twice'),
       ('RED: a parcel lost from the snapshot', vs('slost', {'snapshot-A.dat': snap([1, 3], [7])}), 1, 'a parcel lost'),
       ('RED: a parcel more in the snapshot', vs('smore', {'snapshot-A.dat': snap([1, 2, 3], [7, 8])}), 1,
        'a parcel more'),
       ('RED: a rank\'s shard left beside the merged snapshot',
        vs('sshard', {'snapshot-A.dat': snap([1, 2, 3], [7]), 'snapshot-A.rank1.dat': snap([2])}), 1,
        "snapshot-A.rank1.dat: a rank's shard left in")]
bad = 0
for what, d, want, needle in msg:
    rc, out = run(s1, d)
    ok = rc == want and needle in out
    bad += not ok
    print('%s %s (exit %d)' % ('ok  ' if ok else 'BAD ', what, rc))
    if not ok: print('      wanted %r; ' % needle + out.replace('\n', '\n      '))
for what, d, opt, want in cases:
    rc, out = run(A, d, *opt) if d is not None else opt
    ok = rc == want
    bad += not ok
    print('%s %s (exit %d)' % ('ok  ' if ok else 'BAD ', what, rc))
    if not ok: print('      ' + out.replace('\n', '\n      '))
shutil.rmtree(root)
print('test_rank_compare: %d case(s), %d unexpected' % (len(cases) + len(msg), bad))
sys.exit(1 if bad else 0)

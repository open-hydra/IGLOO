#!/usr/bin/env python3
"""The deposits' dump (depTally) of a one-rank leg against an n-rank leg: counts exact, sums within their bound.

A dump (stepdrive --deposits: OUTPUT/deposits.txt, blocksweep --deposits: OUTPUT/deposits-<s>.txt) holds headers
(`STAGE <step> <k>` or `SWEEP <s>`), each followed by one `DEP <b> <i> <j> <k> <c> <n> <S> <A>` line per block,
deposit cell and component: n deposits, S their sum as finalize receives it, A the sum of their magnitudes. The
components are the mass rows 1..nsm, the momentum nsm+1..nsm+3, the energy nsm+4. g(k) = k u / (1 - k u), u = 2**-53.
With the Eulerian moments on, blocksweep's dump also holds `EULN <N>`, the sweep's Eulerian deposits, and one
`EUA <f> <b> <i> <j> <k> <A_1> ... <A_6>` line per family and geometry cell (read_eul; steady_rank.compare_eul).

  deposit_check.py A B                     rules 1-3: every leg alone, counts exact across legs, sums by the bound
  deposit_check.py A B --src LA LB --order 1|2
                                           also stepdrive's SRC lines of the logs LA, LB (after the last step: the last
                                           stage's sums) against the last header: order 1 exact to the dump, both
                                           legs; order 2 by the finalize rule (geometry cell from its 8 octants)
  deposit_check.py A B --ang LA LB --rmax R --dt DT
                                           also the ANG lines' gas column (gas order 1) by the angular rule: the
                                           printed value runs over the stages and steps, DT the step
  deposit_check.py --selftest              GREEN and each planted RED on generated dumps

Rules (one rank: leg 1; n ranks: leg n):
 1. each leg: n of the three momentum components and of the energy equal; every mass row's n <= the energy's;
    n = 0 => S = 0 and A = 0; A >= 0; |S| <= A (1 + g(n-1)) / (1 - g(n-1));
 2. the same headers, cells and components in both, with the same n;
 3. |S_n - S_1| <= 2 g(n-1) A_1 / (1 - g(n-1));
 4. finalize (gas order 2): |F_n - F_1| <= sum over the 8 octants of 2 g(n_o+7) A_o / (1 - g(n_o+7)), the octant's dual
    cell (i+da, j+db, k+dc), k+dc -> 1 when the dump has one k layer (a 2-D mesh);
 5. gas order 1: F = S exactly on each leg (the same array, no transform);
 7. ANG gas column at step s of an n-stage run (stepdrive: GL = GL0 + c_k (GL - GL0 + dt q), q = sum_c r_c S_c):
    |G_n - G_1| <= 2 g(K) A_s / (1 - g(K)), K = N_d + 5 n s, A_s = sum over the steps <= s of DT sum over their
    stages of R sum_c A_c, N_d the largest n_c over those stages plus N_c; A_c, n_c the theta momentum component
    (nsm+3), N_c the cells, R the largest radius.
Exit 0 when every rule holds, 1 otherwise, 2 on a usage error."""
import random
import sys

U = 2.0 ** -53


def g(k):
    return k * U / (1.0 - k * U) if k > 0 else 0.0


def read_dump(path):
    """[(header, {(b, i, j, k, c): (n, S, A)})] in file order."""
    out, cur = [], None
    with open(path) as f:
        for ln in f:
            w = ln.split()
            if not w:
                continue
            if w[0] in ('STAGE', 'SWEEP'):
                cur = {}
                out.append((' '.join(w), cur))
            elif w[0] == 'DEP':
                if cur is None or len(w) != 9:
                    raise ValueError('%s: a DEP line outside a header or not 9 words: %s' % (path, ln.strip()))
                key = tuple(int(x) for x in w[1:6])
                if key in cur:
                    raise ValueError('%s: %s twice under one header' % (path, key))
                cur[key] = (int(w[6]), float(w[7]), float(w[8]))
    return out


def read_eul(path):
    """The Eulerian tally of a dump's last header: (N, {(f, b, i, j, k): (A_1, ..., A_6)}), N the `EULN` count of the
    Eulerian deposits and the `EUA` magnitudes of family f in geometry cell (i, j, k) of block b (density, number,
    momentum 3, energy: the sums of |d| as the finalize leaves them before the division); (None, {}) without an EULN
    line."""
    n, cells = None, {}
    with open(path) as f:
        for ln in f:
            w = ln.split()
            if not w:
                continue
            if w[0] in ('STAGE', 'SWEEP'):
                n, cells = None, {}
            elif w[0] == 'EULN':
                n = int(w[1])
            elif w[0] == 'EUA':
                if n is None or len(w) != 12:
                    raise ValueError('%s: an EUA line before EULN or not 12 words: %s' % (path, ln.strip()))
                cells[tuple(int(x) for x in w[1:6])] = tuple(float(x) for x in w[6:12])
    return n, cells


def ncomp(cells):
    return max(k[4] for k in cells) if cells else 0


def check_leg(dump, tag):
    """Rule 1 on one leg: a list of failure texts."""
    bad = []
    for head, cells in dump:
        nc = ncomp(cells)
        nsm = nc - 4
        byc = {}
        for (b, i, j, k, c), v in cells.items():
            byc.setdefault((b, i, j, k), {})[c] = v
        for cell, comp in sorted(byc.items()):
            if len(comp) != nc:
                bad.append('%s %s %s: %d components, expected %d' % (tag, head, cell, len(comp), nc))
                continue
            nm = [comp[nsm + d][0] for d in (1, 2, 3)]
            ne = comp[nsm + 4][0]
            if not (nm[0] == nm[1] == nm[2] == ne):
                bad.append('%s %s %s: momentum counts %s, energy %d (one deposit statement without its count)'
                           % (tag, head, cell, nm, ne))
            for r in range(1, nsm + 1):
                if comp[r][0] > ne:
                    bad.append('%s %s %s: mass row %d has %d deposits, the energy %d' % (tag, head, cell, r,
                                                                                         comp[r][0], ne))
            for c, (n, S, A) in sorted(comp.items()):
                if n < 0 or A < 0.0 or A != A or S != S:
                    bad.append('%s %s %s c%d: n %d, A %r, S %r' % (tag, head, cell, c, n, A, S))
                elif n == 0 and (S != 0.0 or A != 0.0):
                    bad.append('%s %s %s c%d: no deposit but S %r, A %r' % (tag, head, cell, c, S, A))
                elif n > 0 and abs(S) > A * (1.0 + g(n - 1)) / (1.0 - g(n - 1)):
                    bad.append('%s %s %s c%d: |S| %r above A %r' % (tag, head, cell, c, S, A))
    return bad


def compare(d1, dn):
    """Rules 2 and 3: (failures, the largest |S_n - S_1| / bound, cells with deposits)."""
    bad, worst, ndep = [], 0.0, 0
    if [h for h, _ in d1] != [h for h, _ in dn]:
        return ['headers differ: %s against %s' % ([h for h, _ in d1][:3], [h for h, _ in dn][:3])], 0.0, 0
    for (head, c1), (_, cn) in zip(d1, dn):
        if set(c1) != set(cn):
            bad.append('%s: the cells or components differ (%d against %d records)' % (head, len(c1), len(cn)))
            continue
        for key in sorted(c1):
            n1, S1, A1 = c1[key]
            nn, Sn, An = cn[key]
            if n1 != nn:
                bad.append('%s %s: %d deposits at one rank, %d at n ranks' % (head, key, n1, nn))
                continue
            if n1 == 0:
                continue
            ndep += 1
            bnd = 2.0 * g(n1 - 1) * A1 / (1.0 - g(n1 - 1))
            d = abs(Sn - S1)
            if d > bnd:
                bad.append('%s %s: |S_n - S_1| = %.3e above its bound %.3e (n %d, A %.6e)' % (head, key, d, bnd, n1, A1))
            elif bnd > 0.0:
                worst = max(worst, d / bnd)
    return bad, worst, ndep


def finalize_bound(cells, b, i, j, k, c, twoD):
    """Rule 4: the bound of geometry cell (i, j, k)'s component c from the one-rank dump's octant cells."""
    tot = 0.0
    for dc in (0, 1):
        for db in (0, 1):
            for da in (0, 1):
                key = (b, i + da, j + db, 1 if twoD else k + dc, c)
                if key in cells:
                    n, S, A = cells[key]
                    if n > 0:
                        tot += 2.0 * g(n + 7) * A / (1.0 - g(n + 7))
    return tot


def read_src(path):
    """stepdrive's SRC lines: {(b, i, j, k): (q1, q2, q3, q4)} (momentum 1-3, energy)."""
    out = {}
    with open(path) as f:
        for ln in f:
            w = ln.split()
            if len(w) == 9 and w[0] == 'SRC':
                out[tuple(int(x) for x in w[1:5])] = tuple(float(x) for x in w[5:9])
    return out


def check_src(d1, dn, s1, sn, order):
    bad = []
    if not s1 or not sn or set(s1) != set(sn):
        return ['SRC lines missing or their cells differ (%d against %d)' % (len(s1), len(sn))]
    c1, cn = d1[-1][1], dn[-1][1]
    nsm = ncomp(c1) - 4
    twoD = max(k[3] for k in c1) == 1
    for cell in sorted(s1):
        b, i, j, k = cell
        for q in range(4):
            c = nsm + 1 + q
            if order == 1:
                for tag, src, cells in (('one rank', s1, c1), ('n ranks', sn, cn)):
                    S = cells.get((b, i, j, k, c), (0, None, 0))[1]
                    if src[cell][q] != S:
                        bad.append('%s SRC %s c%d = %r, the dump %r (gas order 1: no transform)' % (tag, cell, c,
                                                                                                   src[cell][q], S))
            else:
                bnd = finalize_bound(c1, b, i, j, k, c, twoD)
                d = abs(sn[cell][q] - s1[cell][q])
                if d > bnd:
                    bad.append('SRC %s c%d: |F_n - F_1| = %.3e above the finalize bound %.3e' % (cell, c, d, bnd))
    return bad


def read_ang(path):
    out = {}
    with open(path) as f:
        for ln in f:
            w = ln.split()
            if len(w) == 4 and w[0] == 'ANG':
                out[int(w[1])] = float(w[3])
    return out


def check_ang(d1, a1, an, rmax, dt):
    """Rule 7 at every step s >= 1: A_s and N_d from every STAGE header of the steps <= s (n headers a step)."""
    bad, st = [], {}
    for head, cells in d1:
        w = head.split()
        if w[0] == 'STAGE':
            st.setdefault(int(w[1]), []).append(cells)
    if set(a1) != set(an) or not a1:
        return ['ANG steps differ or are missing (%d against %d)' % (len(a1), len(an))]
    steps = sorted(s for s in a1 if s >= 1)
    n = max([len(v) for v in st.values()] or [0])
    if n == 0 or any(len(st.get(s, [])) != n for s in steps):
        return ['ANG: the dump lacks a stage of a step the ANG lines print (%d stages a step)' % n]
    A, nd = 0.0, 0
    for s in steps:
        for cells in st[s]:
            ct = ncomp(cells) - 1
            th = [(m, x) for (b, i, j, k, c), (m, S, x) in cells.items() if c == ct]
            A = A + dt * rmax * sum(x for m, x in th)
            nd = max([nd] + [m + len(th) for m, x in th])
        K = nd + 5 * n * s
        bnd = 2.0 * g(K) * A / (1.0 - g(K))
        d = abs(an[s] - a1[s])
        if d > bnd:
            bad.append('ANG step %d: |G_n - G_1| = %.3e above its bound %.3e' % (s, d, bnd))
    return bad


def run(a, b, src=None, order=1, ang=None, rmax=None, dt=None):
    d1, dn = read_dump(a), read_dump(b)
    bad = check_leg(d1, 'one rank') + check_leg(dn, 'n ranks')
    b2, worst, ndep = compare(d1, dn)
    bad += b2
    if src:
        bad += check_src(d1, dn, read_src(src[0]), read_src(src[1]), order)
    if ang:
        bad += check_ang(d1, read_ang(ang[0]), read_ang(ang[1]), rmax, dt)
    if not ndep:
        bad.append('no cell holds a deposit: the comparison would be vacuous')
    for t in bad[:20]:
        print('[FAIL] deposits: ' + t)
    if bad:
        return 1
    print('[PASS] deposits: %d headers, %d records with deposits, largest |S_n - S_1| / bound %.3f'
          % (len(d1), ndep, worst))
    return 0


# ----------------------------------------------------------------------------------------------------------- selftest
def _fake(rng, plant=None):
    """Two blocks of 3 x 2 deposit cells, nsm 1; deposits per segment (mass, momentum 3, energy) drawn; the one-rank
    sums in segment order, the two-rank sums per block's rank then in rank order (block 1: rank 0, block 2: rank 1);
    returns the two dumps' text and the per-cell sums of both legs."""
    segs = []
    for b in (1, 2):
        for i in range(1, 4):
            for j in range(1, 3):
                for _ in range(rng.randint(0, 6)):
                    mass = rng.uniform(0, 1e-6) if rng.random() < 0.5 else None
                    segs.append(((b, i, j, 1), mass, [rng.uniform(-1, 1) * 1e-3 for _ in range(3)],
                                 rng.uniform(-1, 1) * 10.0))
    cells = sorted({s[0] for s in segs} | {(b, i, j, 1) for b in (1, 2) for i in range(1, 4) for j in range(1, 3)})

    def tally(order_segs, split):
        acc = {}
        parts = [order_segs] if not split else [[s for s in order_segs if s[0][0] == r + 1] for r in (0, 1)]
        tot = {}
        for part in parts:
            loc = {}
            for cell, mass, mom, en in part:
                v = loc.setdefault(cell, {c: [0, 0.0, 0.0] for c in range(1, 6)})
                ds = [(1, mass)] if mass is not None else []
                ds += [(2 + d, mom[d]) for d in range(3)] + [(5, en)]
                for c, d in ds:
                    v[c][1] += d
                    if not (plant == 'count' and c == 5):
                        v[c][0] += 1
                        v[c][2] += abs(d)
            if plant == 'reduce' and part is parts[-1] and split:
                for v in loc.values():
                    for c in v:
                        v[c][0] = 0
                        v[c][2] = 0.0
            for cell, v in loc.items():
                t = tot.setdefault(cell, {c: [0, 0.0, 0.0] for c in range(1, 6)})
                for c in v:
                    t[c][0] += v[c][0]
                    t[c][1] += v[c][1]
                    t[c][2] += v[c][2]
        return tot

    one = tally(segs, False)
    two = tally(list(reversed(segs)), True)
    if plant == 'value':
        cell = max(one, key=lambda x: one[x][5][2])
        two[cell][5][1] += 1e-9 * max(1.0, abs(two[cell][5][1]))

    def text(t):
        out = ['STAGE 1 2']
        for cell in cells:
            v = t.get(cell, {c: [0, 0.0, 0.0] for c in range(1, 6)})
            for c in range(1, 6):
                out.append('DEP %d %d %d %d %d %d %.16e %.16e' % (cell + (c, v[c][0], v[c][1], v[c][2])))
        return '\n'.join(out) + '\n', t
    return text(one), text(two), cells


def selftest():
    import shutil
    import tempfile
    tmp = tempfile.mkdtemp(prefix='deposit_check_')
    try:
        return _selftest(tmp)
    finally:
        shutil.rmtree(tmp)


def _selftest(tmp):
    import os
    rng = random.Random(7)
    cases = [('GREEN', None, 0), ('a count line dropped (energy)', 'count', 1),
             ('a rank left out of the reduction', 'reduce', 1), ('a sum off by 1e-9', 'value', 1)]
    wrong = 0
    for name, plant, want in cases:
        (t1, s1), (tn, sn), cells = _fake(rng, plant)
        a, b = os.path.join(tmp, 'a.txt'), os.path.join(tmp, 'b.txt')
        open(a, 'w').write(t1)
        open(b, 'w').write(tn)
        # gas order 1 SRC lines: the dump's sums (momentum, energy) of each leg
        la, lb = os.path.join(tmp, 'la.txt'), os.path.join(tmp, 'lb.txt')
        for path, s in ((la, s1), (lb, sn)):
            with open(path, 'w') as f:
                for cell in cells:
                    v = s.get(cell, {c: [0, 0.0, 0.0] for c in range(1, 6)})
                    f.write('SRC %d %d %d %d %.16e %.16e %.16e %.16e\n' % (cell + tuple(v[c][1] for c in (2, 3, 4, 5))))
        got = run(a, b, src=(la, lb), order=1)
        ok = got == want
        wrong += not ok
        print('selftest %-32s exit %d, expected %d: %s' % (name, got, want, 'ok' if ok else 'WRONG'))
    # gas order 1 SRC one ulp off on one leg
    (t1, s1), (tn, sn), cells = _fake(rng, None)
    open(a, 'w').write(t1)
    open(b, 'w').write(tn)
    with open(la, 'w') as f, open(lb, 'w') as h:
        for n, cell in enumerate(cells):
            v1 = s1.get(cell, {c: [0, 0.0, 0.0] for c in range(1, 6)})
            vn = sn.get(cell, {c: [0, 0.0, 0.0] for c in range(1, 6)})
            q = [v1[c][1] for c in (2, 3, 4, 5)]
            if n == 0:
                q[3] = q[3] + (abs(q[3]) * 2.0 ** -52 if q[3] else 5e-324)
            f.write('SRC %d %d %d %d %.16e %.16e %.16e %.16e\n' % (cell + tuple(q)))
            h.write('SRC %d %d %d %d %.16e %.16e %.16e %.16e\n' % (cell + tuple(vn[c][1] for c in (2, 3, 4, 5))))
    got = run(a, b, src=(la, lb), order=1)
    wrong += got != 1
    print('selftest %-32s exit %d, expected 1: %s' % ('gas order 1 SRC one ulp off', got, 'ok' if got == 1 else 'WRONG'))
    # gas order 2 (2-D): a geometry cell from its octants' dual cells, w <= 1, the same w on both legs; then the ANG
    # gas column of the one-k-layer dump read as geometry cells (gas order 1), r_c <= rmax
    extra = 0
    for name, plant, want in (('gas order 2 finalize GREEN', None, 0), ('gas order 2 finalize 1e-9 off', 'fin', 1),
                              ('ANG gas column GREEN', None, 0), ('ANG gas column 1e-9 off', 'ang', 1)):
        (t1, s1), (tn, sn), cells = _fake(rng, None)
        open(a, 'w').write(t1)
        open(b, 'w').write(tn)
        if name.startswith('gas order 2'):
            w = {(cell, oc): rng.uniform(0.05, 1.0) for cell in cells for oc in range(8)}
            with open(la, 'w') as f, open(lb, 'w') as h:
                for (bb, i, j, k) in cells:
                    if i > 2 or j > 1:
                        continue
                    for out, sums in ((f, s1), (h, sn)):
                        q = []
                        for c in (2, 3, 4, 5):
                            acc = 0.0
                            for oc in range(8):
                                da, db = oc % 2, (oc // 2) % 2
                                v = sums.get((bb, i + da, j + db, 1))
                                acc = acc + w[((bb, i, j, k), oc)] * (v[c][1] if v else 0.0)
                            q.append(acc)
                        if plant == 'fin' and out is h and (bb, i, j) == (1, 1, 1):
                            q[3] += 1e-9 * max(1.0, abs(q[3]))
                        out.write('SRC %d %d %d %d %.16e %.16e %.16e %.16e\n' % ((bb, i, j, k) + tuple(q)))
            got = run(a, b, src=(la, lb), order=2)
        else:
            r = {cell: rng.uniform(0.19, 0.99) for cell in cells}
            with open(la, 'w') as f, open(lb, 'w') as h:
                for out, sums in ((f, s1), (h, sn)):
                    G = 0.0
                    for cell in cells:
                        v = sums.get(cell)
                        G = G + r[cell] * (v[4][1] if v else 0.0)
                    G = 0.0 + 1.0 * (0.0 - 0.0 + 1e-4 * G)
                    if plant == 'ang' and out is h:
                        G += 1e-9 * max(1.0, abs(G))
                    out.write('ANG 1 %.16e %.16e\n' % (0.0, G))
            got = run(a, b, ang=(la, lb), rmax=0.99, dt=1e-4)
        ok = got == want
        wrong += not ok
        extra += 1
        print('selftest %-32s exit %d, expected %d: %s' % (name, got, want, 'ok' if ok else 'WRONG'))
    print('selftest: %d cases, %d wrong' % (len(cases) + 1 + extra, wrong))
    return 1 if wrong else 0


def main(argv):
    if argv[1:] == ['--selftest']:
        return selftest()
    args = argv[1:]
    try:
        a, b = args[0], args[1]
        src = ang = rmax = dt = None
        order = 1
        if '--src' in args:
            p = args.index('--src')
            src = (args[p + 1], args[p + 2])
        if '--order' in args:
            order = int(args[args.index('--order') + 1])
        if '--ang' in args:
            p = args.index('--ang')
            ang = (args[p + 1], args[p + 2])
            rmax = float(args[args.index('--rmax') + 1])
            dt = float(args[args.index('--dt') + 1])
    except (IndexError, ValueError):
        print(__doc__)
        return 2
    return run(a, b, src, order, ang, rmax, dt)


if __name__ == '__main__':
    sys.exit(main(sys.argv))

#!/usr/bin/env python3
"""Generate the cut-overlap fixtures of IGLOO: blocks of an axis-aligned tensor grid, one of which (H, the owner) cuts
another (G), and the two files ATLAS's BCB writes for such a mesh -- the boundary file, whose codes 105 (a facelet of
H on the cut) and 106 (a facelet of G inside H) carry the donor payload of a 102 record, and the cut file
<prefix>cut.txt -- computed in closed form. On axis-aligned boxes every quantity of the cut is a product of interval
lengths: the open volume of a cell of G is V minus the volume of its box's intersection with H, a piece is the overlap
of one facelet of H with one cell column of G, an open face is a face rectangle minus its overlap with H.

The rules are BCB's, so that a file written here and one BCB writes for the same blocks hold the same integers and the
same reals to round-off:
  - class: a cell of G with open fraction o = 1 - (covered volume)/V at or below 1e-13 and no piece is retired (2); a
    cell holding a piece, or with o below 1 - 1e-12, is cut (1); every other cell is untouched (0). A piece lies on a
    plane of H; where that plane is a node plane of G the piece belongs to the cell on its outer side (out of H), which
    is then cut although wholly open, and the face it lies on is closed (its other side is retired).
  - written open volume: min(V, max(V - covered, 1e-13 V)); position: the open centroid of a cut cell (the cell's centre
    when no more than 1e-10 of it is open), the centre of every other listed cell.
  - merging: every cut cell with o below 0.5 - 1e-12, in (k, j, i) order, joins the face neighbour across an interior
    face that is untouched, or cut with o of 0.5 - 1e-12 or more, and not yet taken, the one farthest along the sum of
    its pieces (score (x_neighbour - x_cell) . sum S_p; within 1e-9 of the best: the first of i-, i+, j-, j+, k-, k+).
    A group is held by its lower (k, j, i) member; groups are numbered by (G, holder k, j, i).
  - FACES: a face of a cut cell with a covered part of area above 1e-12 of the face, and every face between a cut or
    untouched cell and a retired one; the open area vector along increasing index (zero when a side is retired or the
    open part is below 1e-13 of the face) and the centroid of the open part (the face centre when closed).
  - PIECES in the order of H's 105 records, then the cells of G in (k, j, i) order; area vector out of H.
  - RETIRED, and the 106 ghost cells of G: trilinear weights at the cell's centre in the lattice of H's cell centres,
    H's ghost cells across one face kept, across an edge or a corner dropped, the rest renormalised. The 105 ghost
    cells of H: the same in G's lattice, ghost and retired cells dropped, a group's member standing for its holder.
  - PAIRS: H, G, the mean over H's 105 facelets of h(H's cell) / h(G's cell holding the first ghost cell's centre),
    and how many of them exceed 1.01; h = V^(1/3), or sqrt(V / t) with t the k-edge on a one-layer mesh.
A fixture proves what IGLOO reads, not what BCB writes: the generator is checked against BCB-written files of the same
geometry, and a case written by BCB itself is the end-to-end cross-check. Against BCB's files of four such meshes
(equal grids with H's faces on G's node planes, and a layer of cells open by 1e-6 among them) every integer is equal
(classes, groups, indices, counts, the order of the lines) and every real is within 1e-10 of its scale (h^3 for a
volume, h^2 for an area, the largest coordinate for a position, 1 for a weight), measured 7e-15 at most. The centroids
of cells and faces open by less than 1e-3 are within 1e-8 h instead, measured 6.2e-9 h at most: a quotient of two
vanishing quantities, on which BCB built with two compilers differs by 3e-8 of the largest coordinate.

usage: make_cut_case.py <case> <out_dir> [--prefix P] [--spoil NAME]
  writes <out_dir>/<P>bc.txt and <out_dir>/<P>cut.txt, and for the cases with a gas <out_dir>/solfile.tec

cases (dx the cell of drag-stokes's box, 2.5 mm):
  d1     G = [0, 1]^3 of 12^3 cells (block 1, every face 400), H = [0.28, 0.72]^3 of 6^3 cells (block 2, every face on
         the cut): 1512 untouched, 152 cut, 64 retired cells, 96 groups. No gas file.
  cross  drag-stokes's box (60 x 5 x 5 cells, the inlet 401 on face 1, every other face 400) as G (block 1) and
         H = x in [20 dx, 30 dx] on G's grid lines (block 2, 10 x 5 x 5 cells, its nodes G's bit for bit; faces 1
         and 2 on the cut, its lateral faces on G's walls, 400): G's cells 21-30 retired, 20 and 31 cut and wholly
         open. twin() writes the box as one block the same way (the run without the cut).
  shift  as cross with H = x in [20.3 dx, 30.3 dx]: G's cell 21 open 0.3 merged with 20, 22-30 retired, 31 open 0.7.
  end    G = x in [0, 32 dx] (block 2, 32 x 5 x 5 cells of drag-stokes's box, the inlet 401 on face 1, face 2 on the
         cut, the others 400) ends inside H = x in [28.3 dx, 60.3 dx] (block 1, 32 x 5 x 5 cells; face 1 on the cut,
         the others 400): G's cell 29 open 0.3 merged with 28, 30-32 retired, G's face 2 written 106.
  end3   end and a third block, x in [61 dx, 65 dx] (4 x 5 x 5 cells, every face 400), in no pair.

spoils (--spoil NAME: one refusal of IGLOO's reader each, on a case that has what it spoils):
  stray            the 105/106 records written 400, their payloads dropped (a cut file beside a file without them)
  version          line 1 'CUT 2'
  syntax           the line 'FACES <n>' written 'FACE <n>'
  cell-range       the first CELLS line's i written N + 1
  group-pair       the second line of the first group written with group 0 (a group of one cell)
  small-alone      the small member of the first group written with group 0, its partner dropped from CELLS
  vopen            the open volume of the cut cell listed first written 1.5 V
  vopen-zero       the open volume of the cut cell listed first written 0
  partner-vol      the first partner's volume written (1 + 2e-9) V
  partner-vol-in   the first partner's volume written (1 + 5e-10) V: accepted
  pairs-empty      the cut file written with its five sections empty (PAIRS 0 ...), beside the 105/106 records
  retired-gap      the first RETIRED record dropped
  piece-cell       the first piece's cell of G written as an untouched cell
  piece-face       the first piece's facelet of H written as the facelet (1, 1) of H's face 3 (not a 105)
  piece-nopair     the first piece's cell of G written as cell (1, 1, 1) of a block in no pair (end3)
  cell-twice       the first CELLS line written twice
  face-twice       the first FACES line written twice
  retired-twice    the first RETIRED record written twice
  weights-range    the first RETIRED record with two donors or more: its first weight written -0.25, its second raised
                   by as much (the sum kept)
  weights-sum      the first RETIRED record's first weight moved by 0.1 inside [0, 1]
  weights-scale    the first RETIRED record's first weight moved by 1e-9 inside [0, 1]
  retired-donor    the first RETIRED record's first donor written as a retired cell of G
  retired-donor-cut  the first RETIRED record's first donor written as an untouched cell of G, (1, 1, 1)
  retired-edge     the first RETIRED record's first donor written as an edge ghost of H (two indices outside)
  uncut-retired    the cut cell beside a retired cell listed first (and its partner) dropped from CELLS and PIECES
  donor105         the first 105 record's first layer-1 donor written as a retired cell of G
  donor105-member  the first 105 record's first layer-1 donor written as the other member of the group it holds
  donor105-range   the first 105 record's first layer-1 donor written as a cell of its own block
  donor105-empty   the first 105 record written with an empty layer 1 (counts 0 n2)
  donor105-nopair  the first 105 record's first layer-1 donor written as cell (1, 1, 1) of a block in no pair (end3)
  weights105       the first 105 record's first layer-1 weight raised by 1e-9
  donor106-edge    the first 106 record's first layer-1 donor written as an edge ghost of H (two indices outside)
  donor106-face    the first 106 record's first layer-1 donor written as a face ghost of H (index 0): accepted
  donor106-nopair  the first 106 record's first layer-1 donor written as cell (1, 1, 1) of a block in no pair (end3)
  facelet106-nopair  the first facelet of the block in no pair written 106 with the first 106 record's payload (end3)
  mixed            the first 400 facelet of G written as a 102 record with one donor in H
  inlet-covered    G's face 3 written as an inlet (401): its first covered facelet is on a cut cell
  inlet-covered-411  the same, written 411 (the 401's payload, field 2 read as the injection length)
  inlet-retired    the facelets of G's face 3 on retired cells written as an inlet (401)
"""
import argparse
import math
import os
import sys

if os.path.dirname(os.path.abspath(__file__)) not in sys.path:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_box_case as box  # noqa: E402
import bc401  # noqa: E402

O_RETIRED, O_UNCUT, V_FLOOR, O_SMALL = 1.0e-13, 1.0e-12, 1.0e-13, 0.5 - 1.0e-12
OWNER, CUT = 1, 2                      # donor rules: H's cells and first ghosts across a face; G's non-retired cells
DX = box.LX / box.NX                   # drag-stokes's cell along x


def fmt_r(x):
    """ES24.16 as Fortran writes it (a negative zero written as zero)."""
    return "%24.16E" % (x + 0.0)


class Block:
    """An axis-aligned block of a tensor grid: node coordinates per direction (uniform spacing per direction), and per
    face (1..6: i-, i+, j-, j+, k-, k+) a code or 'cut' (a face declared for the cut overlap)."""

    def __init__(self, x, y, z, faces):
        self.nodes = [list(x), list(y), list(z)]
        self.n = [len(a) - 1 for a in self.nodes]
        self.faces = dict(faces)
        for d in range(3):
            a = self.nodes[d]
            h = (a[-1] - a[0]) / self.n[d]
            if any(abs((a[i + 1] - a[i]) - h) > 1e-9 * h for i in range(self.n[d])):
                raise ValueError("a block's spacing must be uniform along each direction")

    def node(self, d, i):
        """Node i along d; beyond the ends the end spacing is repeated (the ghost nodes)."""
        a, n = self.nodes[d], self.n[d]
        if i < 0:
            return a[0] + i * (a[1] - a[0])
        if i > n:
            return a[n] + (i - n) * (a[n] - a[n - 1])
        return a[i]

    def lo(self, d, i):
        return self.node(d, i - 1)

    def hi(self, d, i):
        return self.node(d, i)

    def centre(self, d, i):
        return 0.5 * (self.lo(d, i) + self.hi(d, i))

    def vol(self, c):
        return (self.hi(0, c[0]) - self.lo(0, c[0])) * (self.hi(1, c[1]) - self.lo(1, c[1])) * \
               (self.hi(2, c[2]) - self.lo(2, c[2]))

    def cells(self):
        """Interior cells in (k, j, i) order."""
        return [(i, j, k) for k in range(1, self.n[2] + 1) for j in range(1, self.n[1] + 1)
                for i in range(1, self.n[0] + 1)]

    def bounds(self):
        return [self.nodes[d][0] for d in range(3)], [self.nodes[d][-1] for d in range(3)]


def face_dims(f):
    """(d, the two in-plane directions, m's direction, n's direction) of face f (0-based directions)."""
    d = (f - 1) // 2
    e = [a for a in range(3) if a != d]
    return d, e


def facelets(b, f):
    """Facelets (m, n) of face f in record order (n outer, m inner) with the interior cell behind each."""
    d, e = face_dims(f)
    out = []
    for n in range(1, b.n[e[1]] + 1):
        for m in range(1, b.n[e[0]] + 1):
            c = [0, 0, 0]
            c[e[0]], c[e[1]] = m, n
            c[d] = 1 if f % 2 == 1 else b.n[d]
            out.append((m, n, tuple(c)))
    return out


def ghost_of(b, f, c, layer):
    g = list(c)
    d = (f - 1) // 2
    g[d] = 1 - layer if f % 2 == 1 else b.n[d] + layer
    return tuple(g)


def overlap(a0, a1, b0, b1):
    return max(0.0, min(a1, b1) - max(a0, b0))


def later(a, b):
    """(k, j, i) order: True when cell a comes after cell b."""
    return (a[2], a[1], a[0]) > (b[2], b[1], b[0])


class Pair:
    """The cut of G = blocks[g - 1] by H = blocks[h - 1] (1-based numbers)."""

    def __init__(self, blocks, h, g, two_d):
        self.blocks, self.h, self.g, self.two_d = blocks, h, g, two_d
        H, G = blocks[h - 1], blocks[g - 1]
        self.H, self.G = H, G
        hmin = min(self.size(B, c) for B in (H, G) for c in B.cells())
        xmax = max(abs(B.node(d, i)) for B in (H, G) for d in range(3) for i in range(-2, B.n[d] + 3))
        self.snap = max(1.0e-12 * hmin, 64.0 * sys.float_info.epsilon * xmax)
        self.ru = max(1.0, self.snap / (1.0e-12 * hmin))
        self.Hlo, self.Hhi = H.bounds()
        self.f105 = [f for f in range(1, 7) if H.faces[f] == 'cut']
        self.f106 = [f for f in range(1, 7) if G.faces[f] == 'cut']
        self.classes()
        self.open_faces()
        self.merge()
        self.retired_fills()
        self.fills()

    def size(self, B, c):
        V = B.vol(c)
        if self.two_d:
            return math.sqrt(V / (B.hi(2, c[2]) - B.lo(2, c[2])))
        return V ** (1.0 / 3.0)

    def index_at(self, B, d, x, side):
        """The cell of B along d holding coordinate x; on a node plane (within snap) the cell on the given side
        (-1 lower, +1 upper); None outside the block."""
        for i in range(0, B.n[d] + 1):
            if abs(x - B.node(d, i)) <= self.snap:
                c = i if side < 0 else i + 1
                return c if 1 <= c <= B.n[d] else None
        for i in range(1, B.n[d] + 1):
            if B.lo(d, i) < x < B.hi(d, i):
                return i
        return None

    def classes(self):
        G, H = self.G, self.H
        self.pieces = []                         # (H cell, Hf, m, n, G cell, S, x)
        self.psum = {}
        for f in self.f105:
            d, e = face_dims(f)
            out = -1 if f % 2 == 1 else 1
            p = self.Hlo[d] if out < 0 else self.Hhi[d]
            gd = self.index_at(G, d, p, out)
            for m, n, hc in facelets(H, f):
                r0 = [H.lo(e[0], m), H.hi(e[0], m)]
                r1 = [H.lo(e[1], n), H.hi(e[1], n)]
                cells = []
                for c1 in range(1, G.n[e[1]] + 1):
                    a1 = overlap(r1[0], r1[1], G.lo(e[1], c1), G.hi(e[1], c1))
                    if a1 <= self.snap:
                        continue
                    for c0 in range(1, G.n[e[0]] + 1):
                        a0 = overlap(r0[0], r0[1], G.lo(e[0], c0), G.hi(e[0], c0))
                        if a0 <= self.snap:
                            continue
                        gc = [0, 0, 0]
                        gc[d], gc[e[0]], gc[e[1]] = gd, c0, c1
                        x = [0.0, 0.0, 0.0]
                        x[d] = p
                        x[e[0]] = 0.5 * (max(r0[0], G.lo(e[0], c0)) + min(r0[1], G.hi(e[0], c0)))
                        x[e[1]] = 0.5 * (max(r1[0], G.lo(e[1], c1)) + min(r1[1], G.hi(e[1], c1)))
                        S = [0.0, 0.0, 0.0]
                        S[d] = out * a0 * a1
                        cells.append((tuple(gc), S, x, a0 * a1))
                area = sum(c[3] for c in cells)
                fa = (r0[1] - r0[0]) * (r1[1] - r1[0])
                if gd is None or abs(area - fa) > self.ru * 1.0e-12 * fa:
                    raise ValueError("H %d face %d facelet (%d, %d) lies partly outside G" % (self.h, f, m, n))
                cells.sort(key=lambda t: (t[0][2], t[0][1], t[0][0]))
                for gc, S, x, _ in cells:
                    self.pieces.append((hc, f, m, n, gc, S, x))
                    ps = self.psum.setdefault(gc, [0.0, 0.0, 0.0])
                    for a in range(3):
                        ps[a] += S[a]
        self.cls, self.vopen, self.xpos = {}, {}, {}
        for c in G.cells():
            V = G.vol(c)
            ov = [overlap(G.lo(d, c[d]), G.hi(d, c[d]), self.Hlo[d], self.Hhi[d]) for d in range(3)]
            cov = ov[0] * ov[1] * ov[2]
            o = (V - cov) / V
            centre = [G.centre(d, c[d]) for d in range(3)]
            hasp = c in self.psum
            if o <= self.ru * O_RETIRED and not hasp:
                self.cls[c], self.vopen[c], self.xpos[c] = 2, 0.0, centre
            elif hasp or o < 1.0 - self.ru * O_UNCUT:
                vraw = V - cov
                self.cls[c] = 1
                self.vopen[c] = min(V, max(vraw, V_FLOOR * V))
                if o > 1.0e-10:
                    cc = [0.5 * (max(G.lo(d, c[d]), self.Hlo[d]) + min(G.hi(d, c[d]), self.Hhi[d])) for d in range(3)]
                    self.xpos[c] = [(V * centre[d] - cov * cc[d]) / vraw for d in range(3)]
                else:
                    self.xpos[c] = centre
            else:
                self.cls[c], self.vopen[c], self.xpos[c] = 0, V, centre

    def cls_of(self, c):
        return self.cls.get(c, -1)

    def open_faces(self):
        G = self.G
        self.faces = []                          # (d, idx, S, x), d 0-based, idx the face index triple
        for d in range(3):
            e = [a for a in range(3) if a != d]
            for k in range(1, G.n[2] + 1 + (d == 2)):
                for j in range(1, G.n[1] + 1 + (d == 1)):
                    for i in range(1, G.n[0] + 1 + (d == 0)):
                        idx = [i, j, k]
                        idx[d] -= 1
                        lo = tuple(idx)
                        hi = list(idx)
                        hi[d] += 1
                        hi = tuple(hi)
                        cl = self.cls_of(lo) if idx[d] >= 1 else -1
                        ch = self.cls_of(hi) if hi[d] <= G.n[d] else -1
                        if cl < 1 and ch < 1:
                            continue
                        q = G.node(d, idx[d])
                        r = [(G.lo(a, idx[a]), G.hi(a, idx[a])) for a in e]
                        sfA = (r[0][1] - r[0][0]) * (r[1][1] - r[1][0])
                        scA = 0.0
                        cc = [0.0, 0.0]
                        if self.Hlo[d] - self.snap <= q <= self.Hhi[d] + self.snap:
                            o0 = overlap(r[0][0], r[0][1], self.Hlo[e[0]], self.Hhi[e[0]])
                            o1 = overlap(r[1][0], r[1][1], self.Hlo[e[1]], self.Hhi[e[1]])
                            scA = o0 * o1
                            cc = [0.5 * (max(r[a][0], self.Hlo[e[a]]) + min(r[a][1], self.Hhi[e[a]])) for a in (0, 1)]
                        listed = ((cl == 1 or ch == 1) and scA > self.ru * 1.0e-12 * sfA) or \
                                 (cl in (0, 1) and ch == 2) or (ch in (0, 1) and cl == 2)
                        if not listed:
                            continue
                        fc = [0.5 * (r[0][0] + r[0][1]), 0.5 * (r[1][0] + r[1][1])]
                        x = [0.0, 0.0, 0.0]
                        x[d] = q
                        S = [0.0, 0.0, 0.0]
                        closed = cl == 2 or ch == 2 or abs(sfA - scA) < self.ru * 1.0e-13 * sfA
                        if closed:
                            x[e[0]], x[e[1]] = fc
                        else:
                            Ao = sfA - scA
                            S[d] = Ao
                            for a in (0, 1):
                                x[e[a]] = (sfA * fc[a] - scA * cc[a]) / Ao
                        self.faces.append((d, tuple(idx), S, x))
        self.faces.sort(key=lambda t: (t[0], t[1][2], t[1][1], t[1][0]))
        # closure of every cut cell: its open faces (outward) minus its pieces
        fmap = {(d, idx): S for d, idx, S, _ in self.faces}
        self.closure = 0.0
        for c, cl in self.cls.items():
            if cl != 1:
                continue
            s = [0.0, 0.0, 0.0]
            for d in range(3):
                e = [a for a in range(3) if a != d]
                area = (G.hi(e[0], c[e[0]]) - G.lo(e[0], c[e[0]])) * (G.hi(e[1], c[e[1]]) - G.lo(e[1], c[e[1]]))
                for sgn, off in ((-1.0, -1), (1.0, 0)):
                    idx = list(c)
                    idx[d] += off
                    S = fmap.get((d, tuple(idx)))
                    if S is None:
                        S = [0.0, 0.0, 0.0]
                        S[d] = area
                    for a in range(3):
                        s[a] += sgn * S[a]
            p = self.psum.get(c, [0.0, 0.0, 0.0])
            h2 = self.size(G, c) ** 2
            self.closure = max(self.closure, math.sqrt(sum((s[a] - p[a]) ** 2 for a in range(3))) / h2)

    def merge(self):
        G = self.G
        off = [(-1, 0, 0), (1, 0, 0), (0, -1, 0), (0, 1, 0), (0, 0, -1), (0, 0, 1)]
        taken = set()
        groups = []
        for c in G.cells():
            if self.cls[c] != 1 or not (self.vopen[c] / G.vol(c) < O_SMALL):
                continue
            cand = []
            for o in off:
                nb = (c[0] + o[0], c[1] + o[1], c[2] + o[2])
                if nb not in self.cls or nb in taken:
                    continue
                fr = self.vopen[nb] / G.vol(nb)
                if not (self.cls[nb] == 0 or (self.cls[nb] == 1 and fr >= O_SMALL)):
                    continue
                xn = [G.centre(d, nb[d]) for d in range(3)]
                ps = self.psum.get(c, [0.0, 0.0, 0.0])
                sc = sum((xn[d] - self.xpos[c][d]) * ps[d] for d in range(3))
                cand.append((nb, sc))
            if not cand:
                raise ValueError("G %d cell %s: open fraction below one half and no partner" % (self.g, c))
            best = max(s for _, s in cand)
            nb = next(n for n, s in cand if s >= best - 1.0e-9 * abs(best))
            taken.update((c, nb))
            groups.append((c, nb, nb if later(c, nb) else c))
        groups.sort(key=lambda t: (t[2][2], t[2][1], t[2][0]))
        self.groups = groups                     # (small, partner, holder)
        self.hold = {c: c for c in G.cells()}
        self.grp = {}
        for a, (s, p, hc) in enumerate(groups, 1):
            self.hold[s] = self.hold[p] = hc
            self.grp[s] = self.grp[p] = a

    def donors(self, B, P, rule):
        """Trilinear donors of point P in the lattice of B's cell centres, after the rule: [(cell, weight)]."""
        base, s = [0, 0, 0], [0.0, 0.0, 0.0]
        for d in range(3):
            if d == 2 and self.two_d:
                base[d], s[d] = 1, 0.0
                continue
            h = B.node(d, 1) - B.node(d, 0)
            i = int(math.floor((P[d] - B.node(d, 0)) / h + 0.5))
            t = (P[d] - B.centre(d, i)) / (B.centre(d, i + 1) - B.centre(d, i))
            if t < 0.0:
                i -= 1
                t = (P[d] - B.centre(d, i)) / (B.centre(d, i + 1) - B.centre(d, i))
            if abs(t) <= self.ru * 1.0e-12:
                t = 0.0
            if abs(t - 1.0) <= self.ru * 1.0e-12:
                t = 1.0
            base[d], s[d] = i, t
        kept, wsum = [], 0.0
        for c in (0, 1):
            for b in (0, 1):
                for a in (0, 1):
                    if self.two_d and c == 1:
                        continue
                    sh = [s[0] if a else 1.0 - s[0], s[1] if b else 1.0 - s[1], s[2] if c else 1.0 - s[2]]
                    if self.two_d:
                        sh[2] = 1.0
                    wt = sh[0] * sh[1] * sh[2]
                    if wt == 0.0:
                        continue
                    v = (base[0] + a, base[1] + b, base[2] + c)
                    out = [v[d] < 1 or v[d] > B.n[d] for d in range(3)]
                    if rule == OWNER:
                        if sum(out) > 1:
                            continue
                        if sum(out) == 1 and not any(v[d] in (0, B.n[d] + 1) for d in range(3) if out[d]):
                            continue
                    else:
                        if any(out) or self.cls[v] == 2:
                            continue
                        v = self.hold[v]
                    for q in kept:
                        if q[0] == v:
                            q[1] += wt
                            break
                    else:
                        kept.append([v, wt])
                    wsum += wt
        if not kept:
            raise ValueError("no donor at %s" % (P,))
        kept.sort(key=lambda q: (q[0][2], q[0][1], q[0][0]))
        return [(v, w / wsum) for v, w in kept]

    def retired_fills(self):
        G = self.G
        self.retired = []
        for c in G.cells():
            if self.cls[c] == 2:
                P = [G.centre(d, c[d]) for d in range(3)]
                self.retired.append((c, self.donors(self.H, P, OWNER)))

    def locate(self, B, P):
        """The first interior cell of B in (k, j, i) order whose closed box holds P (within snap)."""
        idx = []
        for d in range(3):
            hits = [i for i in range(1, B.n[d] + 1) if B.lo(d, i) - self.snap <= P[d] <= B.hi(d, i) + self.snap]
            if not hits:
                return None
            idx.append(hits[0])
        return tuple(idx)

    def fills(self):
        G, H = self.G, self.H
        self.rec105, self.rec106 = {}, {}        # (f, m, n) -> [donors of layer 1, donors of layer 2]
        rho = []
        for f in self.f105:
            for m, n, c in facelets(H, f):
                lay = []
                for layer in (1, 2):
                    gh = ghost_of(H, f, c, layer)
                    P = [H.centre(d, gh[d]) for d in range(3)]
                    at = self.locate(G, P)
                    if at is None or self.cls[at] == 2:
                        raise ValueError("H %d face %d (%d, %d): ghost %d has no non-retired donor" % (self.h, f, m, n,
                                                                                                     layer))
                    if layer == 1:
                        rho.append(self.size(H, c) / self.size(G, at))
                    lay.append(self.donors(G, P, CUT))
                self.rec105[(f, m, n)] = lay
        self.ratio = sum(rho) / len(rho)
        self.ncoarse = sum(1 for r in rho if r > 1.01)
        for f in self.f106:
            for m, n, c in facelets(G, f):
                lay = []
                for layer in (1, 2):
                    gh = ghost_of(G, f, c, layer)
                    P = [G.centre(d, gh[d]) for d in range(3)]
                    lay.append(self.donors(H, P, OWNER))
                self.rec106[(f, m, n)] = lay


def cut_mesh(blocks, pairs):
    """The pairs (H, G) of a mesh, cut; group ids numbered over the mesh by (G, holder k, j, i)."""
    two_d = all(B.n[2] == 1 for B in blocks)
    cut = [Pair(blocks, h, g, two_d) for h, g in pairs]
    allg = [(p.g, hc[2], hc[1], hc[0], q, a) for q, p in enumerate(cut) for a, (_, _, hc) in enumerate(p.groups, 1)]
    allg.sort()
    for p in cut:
        p.gid = {}
    for n, (_, _, _, _, q, a) in enumerate(allg, 1):
        cut[q].gid[a] = n
    return cut


def cut_lines(blocks, cut, comment):
    """The text of the cut file, as a list of lines (no newline)."""
    L = ["CUT%8d" % 1, comment, "PAIRS%8d" % len(cut)]
    for p in sorted(cut, key=lambda p: (p.h, p.g)):
        L.append("%8d%8d%s%8d" % (p.h, p.g, fmt_r(p.ratio), p.ncoarse))
    cells = []
    for b, B in enumerate(blocks, 1):
        for c in B.cells():
            for p in cut:
                if p.g != b:
                    continue
                cl, g = p.cls[c], p.grp.get(c, 0)
                if cl == 0 and g == 0:
                    continue
                gid = p.gid[g] if g else 0
                v = p.vopen[c] if cl == 1 else (0.0 if cl == 2 else B.vol(c))
                cells.append("%8d%8d%8d%8d%8d%8d" % (b, c[0], c[1], c[2], cl, gid) + fmt_r(v) +
                             "".join(fmt_r(x) for x in p.xpos[c]))
    L.append("CELLS%8d" % len(cells))
    L += cells
    faces = []
    for b in range(1, len(blocks) + 1):
        rows = []
        for p in cut:
            if p.g == b:
                rows += p.faces
        rows.sort(key=lambda t: (t[0], t[1][2], t[1][1], t[1][0]))
        for d, idx, S, x in rows:
            faces.append("%8d%8d%8d%8d%8d" % (b, d + 1, idx[0], idx[1], idx[2]) + "".join(fmt_r(v) for v in S) +
                         "".join(fmt_r(v) for v in x))
    L.append("FACES%8d" % len(faces))
    L += faces
    pcs = []
    for b in range(1, len(blocks) + 1):
        rows = []
        for p in cut:
            if p.h == b:
                rows += [(f, n, m, p.g, gc[2], gc[1], gc[0], hc, gc, S, x) for hc, f, m, n, gc, S, x in p.pieces]
        rows.sort(key=lambda t: t[:7])
        for f, n, m, g, _, _, _, hc, gc, S, x in rows:
            pcs.append("%8d%8d%8d%8d%8d%8d%8d%8d%8d" % (b, hc[0], hc[1], hc[2], f, g, gc[0], gc[1], gc[2]) +
                       "".join(fmt_r(v) for v in S) + "".join(fmt_r(v) for v in x))
    L.append("PIECES%8d" % len(pcs))
    L += pcs
    ret = []
    nr = 0
    for b in range(1, len(blocks) + 1):
        rows = []
        for p in cut:
            if p.g == b:
                rows += [(c, p.h, dn) for c, dn in p.retired]
        rows.sort(key=lambda t: (t[0][2], t[0][1], t[0][0]))
        for c, h, dn in rows:
            nr += 1
            ret.append("%8d%8d%8d%8d%8d" % (b, c[0], c[1], c[2], len(dn)))
            ret += ["%8d%8d%8d%8d" % (h, v[0], v[1], v[2]) + fmt_r(w) for v, w in dn]
    L.append("RETIRED%8d" % nr)
    L += ret
    return L


def bc_records(blocks, cut, inlet=None):
    """The boundary file as records [header, payload lines]: every block, faces 1..6, n outer, m inner; a 105/106
    record carries its counts and donor lines (layer 1, then layer 2), an inlet the payload line `inlet`."""
    recs = []
    for b, B in enumerate(blocks, 1):
        for f in range(1, 7):
            for m, n, c in facelets(B, f):
                code, pay = B.faces[f], []
                if code == 'cut':
                    lay = None
                    for p in cut:
                        if p.h == b and (f, m, n) in p.rec105:
                            code, lay, other = 105, p.rec105[(f, m, n)], p.g
                        elif p.g == b and (f, m, n) in p.rec106:
                            code, lay, other = 106, p.rec106[(f, m, n)], p.h
                    if lay is None:
                        raise ValueError("block %d face %d (%d, %d) is declared cut but lies in no pair" % (b, f, m, n))
                    pay.append("%8d%8d" % (len(lay[0]), len(lay[1])))
                    for dn in lay:
                        pay += ["%8d%8d%8d%8d" % (other, v[0], v[1], v[2]) + fmt_r(w) for v, w in dn]
                elif code == box.BCDEF_INLET:
                    pay.append(inlet.rstrip("\n"))
                recs.append(["%8d%8d%8d%8d%8d%8d" % (b, c[0], c[1], c[2], f, code), pay])
    return recs


def write_solfile(path, blocks):
    """The uniform gas of the box writer on every block (its variables, their values)."""
    with open(path, "w") as f:
        f.write(' TITLE="IGLOO verification: uniform-gas box, cut overlap"\n')
        f.write(box.VARLINE)
        for b, B in enumerate(blocks, 1):
            I, J, K = (B.n[d] + 1 for d in range(3))
            f.write(f' Zone T="block: {b}",I={I},J={J},K={K}\n')
            f.write(' ,DATAPACKING=BLOCK,  VARLOCATION=([4-21]=CELLCENTERED)\n')
            for d in range(3):
                f.writelines(f"  {B.nodes[d][(i, j, k)[d]]:.15E}\n"
                             for k in range(K) for j in range(J) for i in range(I))
            ncell = B.n[0] * B.n[1] * B.n[2]
            for _, val in box.GAS_VARS:
                f.writelines([f"  {val:.15E}\n"] * ncell)


def uniform(x0, x1, n):
    return [x0 + (x1 - x0) * i / n for i in range(n + 1)]


def case(name):
    """(blocks, pairs, gas file wanted) of a named case."""
    if name == 'd1':
        G = Block(uniform(0.0, 1.0, 12), uniform(0.0, 1.0, 12), uniform(0.0, 1.0, 12), {f: 400 for f in range(1, 7)})
        H = Block(uniform(0.28, 0.72, 6), uniform(0.28, 0.72, 6), uniform(0.28, 0.72, 6),
                  {f: 'cut' for f in range(1, 7)})
        return [G, H], [(2, 1)], False
    if name in ('cross', 'shift'):
        gf = {f: box.BCDEF_WALL for f in range(1, 7)}
        gf[1] = box.BCDEF_INLET
        hf = {f: box.BCDEF_WALL for f in range(1, 7)}
        hf[1] = hf[2] = 'cut'
        gx = uniform(0.0, box.LX, box.NX)
        G = Block(gx, uniform(0.0, box.LY, box.NY), uniform(0.0, box.LZ, box.NZ), gf)
        # cross: H's nodes are G's own (bit for bit), so the box as one block (twin) is the same mesh
        hx = gx[20:31] if name == 'cross' else [(20.3 + i) * DX for i in range(11)]
        H = Block(hx, uniform(0.0, box.LY, box.NY), uniform(0.0, box.LZ, box.NZ), hf)
        return [G, H], [(2, 1)], True
    if name in ('end', 'end3'):
        gf = {f: box.BCDEF_WALL for f in range(1, 7)}
        gf[1], gf[2] = box.BCDEF_INLET, 'cut'
        hf = {f: box.BCDEF_WALL for f in range(1, 7)}
        hf[1] = 'cut'
        H = Block([(28.3 + i) * DX for i in range(33)], uniform(0.0, box.LY, box.NY), uniform(0.0, box.LZ, box.NZ), hf)
        G = Block([i * DX for i in range(33)], uniform(0.0, box.LY, box.NY), uniform(0.0, box.LZ, box.NZ), gf)
        if name == 'end':
            return [H, G], [(1, 2)], True
        T = Block([(61 + i) * DX for i in range(5)], uniform(0.0, box.LY, box.NY), uniform(0.0, box.LZ, box.NZ),
                  {f: box.BCDEF_WALL for f in range(1, 7)})
        return [H, G, T], [(1, 2)], True
    raise SystemExit('unknown case ' + name)


# ---------------------------------------------------------------------------------------------------------- spoils

def section(lines, key):
    """(index of the header line, count) of a section of the cut file."""
    i = next(n for n, l in enumerate(lines) if l.split() and l.split()[0] == key)
    return i, int(lines[i].split()[1])


def set_count(lines, key, delta):
    i, n = section(lines, key)
    lines[i] = "%s%8d" % (key, n + delta)


def retired_records(lines):
    """[(first line, last line + 1)] of the RETIRED records."""
    i, n = section(lines, 'RETIRED')
    out, a = [], i + 1
    for _ in range(n):
        nd = int(lines[a].split()[4])
        out.append((a, a + 1 + nd))
        a += 1 + nd
    return out


def spoil(name, blocks, cut, lines, recs, inlet):
    """Apply spoil `name` to the cut file's lines and the boundary records, in place."""
    G = cut[0].G
    ic, nc = section(lines, 'CELLS')
    cl = [lines[ic + 1 + q].split() for q in range(nc)]
    if name == 'stray':
        for r in recs:
            t = r[0].split()
            if t[5] in ('105', '106'):
                r[0] = "%8d%8d%8d%8d%8d%8d" % (int(t[0]), int(t[1]), int(t[2]), int(t[3]), int(t[4]), 400)
                r[1] = []
    elif name == 'version':
        lines[0] = "CUT%8d" % 2
    elif name == 'cell-range':
        t = cl[0]
        b = int(t[0])
        lines[ic + 1] = lines[ic + 1][:8] + "%8d" % (blocks[b - 1].n[0] + 1) + lines[ic + 1][16:]
    elif name in ('group-pair', 'small-alone', 'partner-vol', 'partner-vol-in'):
        q = next(q for q, t in enumerate(cl) if int(t[5]) > 0)
        gid = cl[q][5]
        mates = [r for r, t in enumerate(cl) if t[5] == gid]
        if name == 'group-pair':
            r = ic + 1 + mates[1]
            lines[r] = lines[r][:40] + "%8d" % 0 + lines[r][48:]
        elif name in ('partner-vol', 'partner-vol-in'):
            p = next(r for r in mates if cl[r][4] == '0')
            t = cl[p]
            V = blocks[int(t[0]) - 1].vol((int(t[1]), int(t[2]), int(t[3])))
            r = ic + 1 + p
            lines[r] = lines[r][:48] + fmt_r((1.0 + (2.0e-9 if name == 'partner-vol' else 5.0e-10)) * V) + lines[r][72:]
        else:
            small = next(r for r in mates if cl[r][4] == '1')
            part = next(r for r in mates if cl[r][4] == '0')
            r = ic + 1 + small
            lines[r] = lines[r][:40] + "%8d" % 0 + lines[r][48:]
            del lines[ic + 1 + part]
            set_count(lines, 'CELLS', -1)
    elif name in ('vopen', 'vopen-zero'):
        q = next(q for q, t in enumerate(cl) if t[4] == '1')
        t = cl[q]
        V = blocks[int(t[0]) - 1].vol((int(t[1]), int(t[2]), int(t[3])))
        v = 1.5 * V if name == 'vopen' else 0.0
        lines[ic + 1 + q] = lines[ic + 1 + q][:48] + fmt_r(v) + lines[ic + 1 + q][72:]
    elif name == 'pairs-empty':
        lines[2:] = ["PAIRS%8d" % 0, "CELLS%8d" % 0, "FACES%8d" % 0, "PIECES%8d" % 0, "RETIRED%8d" % 0]
    elif name == 'retired-gap':
        a, z = retired_records(lines)[0]
        del lines[a:z]
        set_count(lines, 'RETIRED', -1)
    elif name == 'piece-cell':
        ip, _ = section(lines, 'PIECES')
        g = next(c for c in G.cells() if cut[0].cls[c] == 0 and c not in cut[0].grp)
        lines[ip + 1] = lines[ip + 1][:48] + "%8d%8d%8d" % g + lines[ip + 1][72:]
    elif name == 'piece-face':
        ip, _ = section(lines, 'PIECES')
        lines[ip + 1] = lines[ip + 1][:8] + "%8d%8d%8d%8d" % (1, 1, 1, 3) + lines[ip + 1][40:]
    elif name == 'piece-nopair':
        ip, _ = section(lines, 'PIECES')
        lines[ip + 1] = lines[ip + 1][:40] + "%8d%8d%8d%8d" % (len(blocks), 1, 1, 1) + lines[ip + 1][72:]
    elif name in ('donor105', 'donor105-member', 'donor105-range', 'donor105-empty', 'donor105-nopair', 'weights105'):
        r = next(r for r in recs if r[0].split()[5] == '105')
        if name == 'donor105':
            g = next(c for c in G.cells() if cut[0].cls[c] == 2)
            r[1][1] = r[1][1][:8] + "%8d%8d%8d" % g + r[1][1][32:]
        elif name == 'donor105-member':
            p = cut[0]
            r, x = next((r, x) for r in recs if r[0].split()[5] == '105'
                        for x in range(1, 1 + int(r[1][0].split()[0]))
                        if tuple(int(v) for v in r[1][x].split()[1:4]) in p.grp)
            d = tuple(int(v) for v in r[1][x].split()[1:4])
            other = next(q for q in p.grp if p.grp[q] == p.grp[d] and q != d)
            r[1][x] = r[1][x][:8] + "%8d%8d%8d" % other + r[1][x][32:]
        elif name == 'donor105-range':
            r[1][1] = "%8d" % int(r[0].split()[0]) + r[1][1][8:]
        elif name == 'donor105-empty':
            n1, n2 = (int(v) for v in r[1][0].split())
            r[1] = ["%8d%8d" % (0, n2)] + r[1][1 + n1:]
        elif name == 'donor105-nopair':
            r[1][1] = "%8d%8d%8d%8d" % (len(blocks), 1, 1, 1) + r[1][1][32:]
        else:
            w = float(r[1][1].split()[4]) + 1.0e-9
            r[1][1] = r[1][1][:32] + fmt_r(w)
    elif name in ('donor106-edge', 'donor106-face'):
        r = next(r for r in recs if r[0].split()[5] == '106')
        v = (0, 0, 1) if name == 'donor106-edge' else (0, 1, 1)
        r[1][1] = r[1][1][:8] + "%8d%8d%8d" % v + r[1][1][32:]
    elif name == 'donor106-nopair':
        r = next(r for r in recs if r[0].split()[5] == '106')
        r[1][1] = "%8d%8d%8d%8d" % (len(blocks), 1, 1, 1) + r[1][1][32:]
    elif name == 'facelet106-nopair':
        r6 = next(r for r in recs if r[0].split()[5] == '106')
        r = next(r for r in recs if int(r[0].split()[0]) == len(blocks))
        r[0] = r[0][:40] + "%8d" % 106
        r[1] = list(r6[1])
    elif name == 'mixed':
        r = next(r for r in recs if r[0].split()[5] == '400' and r[0].split()[0] == str(cut[0].g))
        t = r[0].split()
        r[0] = "%8d%8d%8d%8d%8d%8d" % (int(t[0]), int(t[1]), int(t[2]), int(t[3]), int(t[4]), 102)
        r[1] = ["%8d%8d" % (1, 0), "%8d%8d%8d%8d" % (cut[0].h, 1, 1, 1) + fmt_r(1.0)]
    elif name == 'cell-twice':
        lines.insert(ic + 1, lines[ic + 1])
        set_count(lines, 'CELLS', 1)
    elif name == 'face-twice':
        i, _ = section(lines, 'FACES')
        lines.insert(i + 1, lines[i + 1])
        set_count(lines, 'FACES', 1)
    elif name == 'retired-twice':
        a, z = retired_records(lines)[0]
        lines[z:z] = lines[a:z]
        set_count(lines, 'RETIRED', 1)
    elif name == 'weights-range':
        a, _ = next((a, z) for a, z in retired_records(lines) if z - a > 2)
        w1, w2 = float(lines[a + 1][32:]), float(lines[a + 2][32:])
        lines[a + 1] = lines[a + 1][:32] + fmt_r(-0.25)
        lines[a + 2] = lines[a + 2][:32] + fmt_r(w2 + (w1 + 0.25))
    elif name in ('weights-sum', 'weights-scale'):
        a, _ = retired_records(lines)[0]
        w, dw = float(lines[a + 1][32:]), (0.1 if name == 'weights-sum' else 1.0e-9)
        lines[a + 1] = lines[a + 1][:32] + fmt_r(w + dw if w + dw <= 1.0 else w - dw)
    elif name in ('retired-donor', 'retired-donor-cut'):
        a, _ = retired_records(lines)[0]
        if name == 'retired-donor':
            g = next(c for c in G.cells() if cut[0].cls[c] == 2)
        else:
            g = (1, 1, 1)
            assert cut[0].cls[g] == 0
        lines[a + 1] = "%8d%8d%8d%8d" % ((cut[0].g,) + g) + lines[a + 1][32:]
    elif name == 'retired-edge':
        a, _ = retired_records(lines)[0]
        lines[a + 1] = "%8d%8d%8d%8d" % (cut[0].h, 0, 0, 1) + lines[a + 1][32:]
    elif name == 'uncut-retired':
        p = cut[0]
        off = [(-1, 0, 0), (1, 0, 0), (0, -1, 0), (0, 1, 0), (0, 0, -1), (0, 0, 1)]
        c = next(c for c in G.cells() if p.cls[c] == 1 and
                 any(p.cls.get((c[0] + o[0], c[1] + o[1], c[2] + o[2])) == 2 for o in off))
        drop = [c] + ([q for q in p.grp if p.grp[q] == p.grp[c] and q != c] if c in p.grp else [])
        keys = ["%8d%8d%8d%8d" % ((p.g,) + q) for q in drop]
        n0 = len(lines)
        lines[:] = [l for q, l in enumerate(lines) if not (ic < q <= ic + nc and l[:32] in keys)]
        set_count(lines, 'CELLS', len(lines) - n0)
        ip, npc = section(lines, 'PIECES')
        gk = ["%8d%8d%8d%8d" % ((p.g,) + q) for q in drop]
        kept = [l for l in lines[ip + 1:ip + 1 + npc] if l[40:72] not in gk]
        lines[ip + 1:ip + 1 + npc] = kept
        set_count(lines, 'PIECES', len(kept) - npc)
    elif name == 'syntax':
        i, n = section(lines, 'FACES')
        lines[i] = "FACE%8d" % n
    elif name in ('inlet-covered', 'inlet-covered-411', 'inlet-retired'):
        p = cut[0]
        for r in recs:
            t = [int(v) for v in r[0].split()]
            if t[0] != p.g or t[4] != 3:
                continue
            if name == 'inlet-retired' and p.cls[(t[1], t[2], t[3])] != 2:
                continue
            r[0] = "%8d%8d%8d%8d%8d%8d" % (t[0], t[1], t[2], t[3], t[4], box.BCDEF_INLET)
            r[1] = [inlet.rstrip("\n")]
    else:
        raise SystemExit('unknown spoil ' + name)


def write(name, out_dir, prefix='', spoil_name=None, gas_file=True):
    """Write case `name` (spoiled by `spoil_name`) into out_dir: <prefix>cut.txt, <prefix>bc.txt and, for a case with
    a gas and gas_file, solfile.tec."""
    blocks, pairs, gas = case(name)
    cut = cut_mesh(blocks, pairs)
    for p in cut:
        if p.closure > 1.0e-11:
            raise SystemExit('cut cell does not close: %.3e h^2' % p.closure)
    comment = ("# make_cut_case.py %s: the closed-form cut of axis-aligned blocks, BCB's rules, snap %.2E m"
               % (name, max(p.snap for p in cut)))
    lines = cut_lines(blocks, cut, comment)
    inlet = box.inlet_data(box.KV, box.KT, box.RP)
    recs = bc_records(blocks, cut, inlet)
    if spoil_name:
        spoil(spoil_name, blocks, cut, lines, recs, inlet)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, prefix + 'cut.txt'), 'w') as f:
        f.write("\n".join(lines) + "\n")
    bc = os.path.join(out_dir, prefix + 'bc.txt')
    with open(bc, 'w') as f:
        for h, pay in recs:
            f.write("\n".join([h] + pay) + "\n")
    if any(B.faces[f] == box.BCDEF_INLET for B in blocks for f in range(1, 7)):
        bc401.convert(bc, quiet=True)
    if spoil_name == 'inlet-covered-411':
        # bc401 converts 401 lines only: G's face-3 inlet records become 411 after it, their payloads kept
        g = "%8d" % cut[0].g
        with open(bc) as f:
            text = f.read().split("\n")
        for q, l in enumerate(text):
            t = l.split()
            if len(t) == 6 and l[:8] == g and t[4] == '3' and t[5] == str(box.BCDEF_INLET):
                text[q] = l[:40] + "%8d" % 411
        with open(bc, 'w') as f:
            f.write("\n".join(text))
    if gas and gas_file:
        write_solfile(os.path.join(out_dir, 'solfile.tec'), blocks)


def twin(out_dir):
    """The box of cases cross and shift as one block, written as those cases write their block G (the same nodes,
    records and gas): out_dir/bc.txt and out_dir/solfile.tec."""
    blocks, _, _ = case('cross')
    G = blocks[0]
    os.makedirs(out_dir, exist_ok=True)
    bc = os.path.join(out_dir, 'bc.txt')
    with open(bc, 'w') as f:
        for h, pay in bc_records([G], [], box.inlet_data(box.KV, box.KT, box.RP)):
            f.write("\n".join([h] + pay) + "\n")
    bc401.convert(bc, quiet=True)
    write_solfile(os.path.join(out_dir, 'solfile.tec'), [G])


def main():
    ap = argparse.ArgumentParser(usage=__doc__)
    ap.add_argument('case')
    ap.add_argument('out_dir')
    ap.add_argument('--prefix', default='')
    ap.add_argument('--spoil', default=None)
    a = ap.parse_args()
    write(a.case, a.out_dir, a.prefix, a.spoil)


if __name__ == '__main__':
    main()

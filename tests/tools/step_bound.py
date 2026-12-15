"""The step bound of the time-accurate offer (src/lib/coupling/IGLOO_Mod_Step.f90 next_step), independent of the code:
the linear coupled slip and heat systems of parcels on an axis-aligned box with IGLOO's gas-order-2 kernels, their
spectral radius (numpy), the bound in closed form, and the drag factor's table.

Kernels on a box (nodes per axis; gas nodes at the cell centres, a ghost centre mirrored about the face): dual cell
g = 1 .. N+1 per axis spans centres g-1 .. g; a parcel samples the multilinear weights of its dual cell's nodes, a ghost
node being 2 u_1 - u_2 per axis (the linear fill of a face that is not a connection); it deposits into its dual cell,
which the geometry cells overlapping it share by their half-cell volumes (finalizeSRC). A one-layer box is planar 2-D.
Two blocks joined by 101 along x (deck E1) are the one box of both: the dual cell across the face sums both members
and its ghost nodes sit at the partner's centres."""
import itertools
import math
import numpy as np

PI = math.pi


class Box:
    def __init__(self, xn, yn, zn):
        self.nodes = [np.asarray(xn, float), np.asarray(yn, float), np.asarray(zn, float)]
        self.n = [len(a) - 1 for a in self.nodes]
        self.dims = 2 if self.n[2] == 1 else 3
        self.h = [np.diff(a) for a in self.nodes]
        self.c = [0.5 * (a[1:] + a[:-1]) for a in self.nodes]
        self.cg = [np.concatenate(([2 * a[0] - c[0]], c, [2 * a[-1] - c[-1]])) for a, c in zip(self.nodes, self.c)]
        self.ncell = self.n[0] * self.n[1] * self.n[2]
        self.vol = np.array([self.h[0][i] * self.h[1][j] * self.h[2][k] for k in range(self.n[2])
                             for j in range(self.n[1]) for i in range(self.n[0])])

    def axis(self, ax, x):
        N, cg, h = self.n[ax], self.cg[ax], self.h[ax]
        g = min(max(int(np.searchsorted(cg[1:N + 1], x, side='right')), 0), N)
        t = (x - cg[g]) / (cg[g + 1] - cg[g])
        W = np.zeros(N)
        for node, w in ((g, 1 - t), (g + 1, t)):
            if 1 <= node <= N:
                W[node - 1] += w
            else:
                q = 0 if node == 0 else N - 1
                W[q] += 2 * w
                W[q + (1 if node == 0 else -1)] -= w
        cells = [c for c in (g - 1, g) if 0 <= c < N]
        D = np.zeros(N)
        for c in cells:
            D[c] = h[c] / sum(h[e] for e in cells)
        return g + 1, W, D

    def kernels(self, x):
        geo, dual, Ws, Ds = [], [], [], []
        for ax in range(3):
            if ax < self.dims:
                g, W, D = self.axis(ax, x[ax])
            else:
                g, W, D = 1, np.ones(1), np.ones(1)
            gc = min(max(int(np.searchsorted(self.nodes[ax], x[ax], side='right')) - 1, 0), self.n[ax] - 1)
            geo.append(gc); dual.append(g); Ws.append(W); Ds.append(D)
        flat = geo[0] + self.n[0] * (geo[1] + self.n[1] * geo[2])
        return flat, tuple(dual), np.einsum('i,j,k->kji', *Ws).ravel(), np.einsum('i,j,k->kji', *Ds).ravel()

    def ring(self, dual):
        """2 per axis along which the dual cell holds ghost nodes (every face of these decks is a 400)"""
        return 2.0 ** sum(1 for ax in range(self.dims) if dual[ax] in (1, self.n[ax] + 1))


def box_of(blocks):
    """the Box of a read_solfile deck (one block, or blocks stacked along x sharing their y and z nodes)"""
    xs = list(blocks[0]['xs'])
    for b in blocks[1:]:
        assert abs(b['xs'][0] - xs[-1]) < 1e-12 and b['ys'] == blocks[0]['ys'] and b['zs'] == blocks[0]['zs']
        xs += list(b['xs'][1:])
    return Box(xs, blocks[0]['ys'], blocks[0]['zs'])


def gas_of(blocks):
    b = blocks[0]
    return dict(rho=b['Roi( 1 )'][0], mu=b['MIL'][0], k=b['KL'][0], gam=b['GAM'][0], R=b['R'][0], T=b['T'][0])


def parcel(box, x, d, N, gas, rho_p=2950.0, cp=1250.0):
    """a Stokes, Nu = 2 parcel: slip rate a = 18 mu/(rho_p d^2), heat rate b = 12 k/(rho_p c_p d^2), mass M = N m"""
    return dict(x=x, M=N * PI / 6 * rho_p * d ** 3, cp=cp, a=18 * gas['mu'] / (rho_p * d * d),
                b=12 * gas['k'] / (rho_p * cp * d * d), k=box.kernels(x))


def _system(box, ps, gas, ch):
    used = np.zeros(box.ncell, bool)
    for p in ps:
        used |= (p['k'][2] != 0) | (p['k'][3] != 0)
    cells = np.nonzero(used)[0]
    nc, J = len(cells), len(ps)
    cv = gas['R'] / (gas['gam'] - 1)
    G = gas['rho'] * box.vol[cells] * (cv if ch == 'heat' else 1.0)
    A = np.zeros((nc + J, nc + J))
    for j, p in enumerate(ps):
        W, D = p['k'][2][cells], p['k'][3][cells]
        r = p['a'] if ch == 'slip' else p['b']
        load = p['M'] * (p['cp'] if ch == 'heat' else 1.0)
        A[nc + j, :nc] += r * W
        A[nc + j, nc + j] -= r
        A[:nc, :nc] -= np.outer(D * load * r / G, W)
        A[:nc, nc + j] += D * load * r / G
    return A


def true_rate(box, ps, gas):
    """the spectral radius of the coupled linear system, the larger of the slip's and the heat's"""
    return max(np.abs(np.linalg.eigvals(_system(box, ps, gas, ch))).max() for ch in ('slip', 'heat'))


def bound(box, ps, gas, order=2, ring=True):
    """the offer's rate bound: per cell c the largest rate of a parcel loading c plus the loads over c's gas mass;
    gas order 1: a parcel loads its geometry cell; gas order 2: its dual cell's cells, split as the deposit, the load of
    a dual cell with ghost nodes times its ring factor (ring=False: without it)"""
    cv = gas['R'] / (gas['gam'] - 1)
    out = 0.0
    for ch in ('slip', 'heat'):
        mx = np.zeros(box.ncell); sm = np.zeros(box.ncell)
        for p in ps:
            r = p['a'] if ch == 'slip' else p['b']
            load = p['M'] * (p['cp'] if ch == 'heat' else 1.0)
            if order == 1:
                D = np.zeros(box.ncell); D[p['k'][0]] = 1.0
            else:
                D = p['k'][3] * (box.ring(p['k'][1]) if ring else 1.0)
            mx = np.maximum(mx, np.where(D > 0, r, 0.0))
            sm += D * load * r
        out = max(out, (mx + sm / (gas['rho'] * box.vol * (cv if ch == 'heat' else 1.0))).max())
    return out


def r1(p, eps=1e-3):
    return min(1.0, (math.factorial(p + 1) * eps) ** (1.0 / (p + 1)))


def lattice(xc, yc, zc, hx, hy, hz, dims, al=0.55, c0=0.05):
    """parcels around the centre (xc, yc, zc) of a cell of widths h: offsets al*h (al > 0.5: in the neighbours, still in
    a dual cell holding the centre); the middle one c0*h off the centre (no parcel on a dual node or a face)"""
    out = []
    for s, t, u in itertools.product((-1, 0, 1), (-1, 0, 1), (-1, 0, 1) if dims == 3 else (0,)):
        out.append((round(xc + s * al * hx + (c0 * hx if s == 0 else 0), 9),
                    round(yc + t * al * hy + (c0 * hy if t == 0 else 0), 9),
                    round(zc + u * al * hz + (c0 * hz if u == 0 else 0), 9) if dims == 3 else zc))
    return out


# ---- the drag factor (src/lib/Lib_Drag.f90 laws, the table of next_step)
TOLL = 9.999999682655225e-21            # the Fortran parameter toll = 1e-20, a default-real literal


def cd(law, Re, Ma=0.0, G=1.4, Tr=1.0):
    if law == 'Stokes':
        return 24.0 / (Re + TOLL)
    if law == 'Newton':
        return 0.45
    if law in ('Schiller-Naumann', 'Wen-Yu'):
        if law == 'Wen-Yu' and Re > 1000:
            return 0.43
        return 24.0 / (Re + TOLL) * (1.0 + 0.15 * Re ** 0.687)
    if law == 'Morsi-Alexander':
        for top, a1, a2, a3 in ((0.1, 0, 24, 0), (1.0, 3.69, 22.73, 0.0903), (10, 1.222, 29.1667, -3.8889),
                                (100, 0.6167, 46.5, -116.67), (1000, 0.3644, 98.33, -2778),
                                (5000, 0.357, 148.62, -4.75e4), (10000, 0.46, -490.546, 57.87e4)):
            if Re <= top:
                break
        else:
            a1, a2, a3 = 0.5191, -1662.5, 5.4167e6
        return a1 + a2 / (Re + TOLL) + a3 / (Re * Re + TOLL)
    if law == 'Carlson-Hoglund':
        return cd('Wen-Yu', Re) * (1.0 + math.exp(-0.427 / (Ma ** 4.63 + TOLL) - 3.0 / (Re ** 0.88 + TOLL))) / \
            (1.0 + Ma / (Re + TOLL) * (3.82 + 1.28 * math.exp(-1.25 * Re / (Ma + TOLL))))
    if law == 'Henderson':
        if Ma > 1.0:
            raise ValueError('Henderson: the subsonic branch only')
        s = math.sqrt(0.5 * G)
        q = 0.03 * Re + 0.48 * Re ** 0.5
        return (24.0 / (Re + Ma * s * (4.33 + (3.65 - 1.53 * Tr) / (1.0 + 0.353 * Tr)
                                       * math.exp(-0.247 * Re / (Ma * s + TOLL))) + TOLL)
                + math.exp(-0.5 * Ma / (Re ** 0.5 + TOLL)) * ((4.5 + 0.38 * q) / (1.0 + q) + 0.1 * Ma ** 2 + 0.2 * Ma ** 8)
                + 0.6 * Ma * s * (1.0 - math.exp(-Ma / (Re + TOLL))))
    raise ValueError(law)


LG0, NPD, NN, H = -6.0, 200, 2800, 1e-6


def factor_table(law):
    """running maximum over the nodes Re_i = 10**(LG0 + (i - 0.5)/NPD) of 1 + dln(Cd Re)/dln Re at Ma = 0 (centred,
    relative step H), at least 1; Stokes: 1"""
    if law == 'Stokes':
        return [1.0] * NN
    out, run = [], 1.0
    den = math.log(1.0 + H) - math.log(1.0 - H)
    for i in range(1, NN + 1):
        re = 10.0 ** (LG0 + (i - 0.5) / NPD)
        s = (math.log(cd(law, re * (1 + H)) * re * (1 + H)) - math.log(cd(law, re * (1 - H)) * re * (1 - H))) / den
        if math.isfinite(s):
            run = max(run, 1.0 + s)
        out.append(run)
    return out


def factor(tab, re_max):
    n = math.ceil((math.log10(max(re_max, 1e-6)) - LG0) * NPD + 0.5)
    return tab[min(max(n, 1), NN) - 1]


def drag_rate(law, d, w, gas, rho_p=2950.0):
    """the secant drag rate [1/s] of a parcel of diameter d at slip w (the offer's, Re floored at 1e-6)"""
    Re = max(gas['rho'] * abs(w) * d / gas['mu'], 1e-6)
    Ma = abs(w) / math.sqrt(gas['gam'] * gas['R'] * gas['T'])
    return 0.75 * cd(law, Re, Ma) * Re * gas['mu'] / (rho_p * d * d)


def one_step(law, d, w, dt, p, gas):
    """the slip after one shared step of p stages (Shu-Osher rows, the drag at each stage's slip)"""
    rows = {1: (1.0,), 2: (1.0, 0.5), 3: (1.0, 0.25, 2.0 / 3.0)}[p]
    w0 = w
    for c in rows:
        w = w0 + c * (w - w0 - dt * drag_rate(law, d, w, gas) * w)
    return w


def exact_slip(law, d, w, dt, gas, n=20000):
    """the slip after dt, RK4 on n substeps"""
    h = dt / n
    f = lambda x: -drag_rate(law, d, x, gas) * x
    for _ in range(n):
        k1 = f(w); k2 = f(w + 0.5 * h * k1); k3 = f(w + 0.5 * h * k2); k4 = f(w + h * k3)
        w += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return w

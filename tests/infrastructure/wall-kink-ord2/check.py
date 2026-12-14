#!/usr/bin/env python3
"""Gate for a parcel past the outer edge of the gas dual of a single-layer (mesh2D) block, at a wall kink.

Under gas-order = 2 a parcel is tracked on the dual mesh, whose wall row ends at the chord between ghost nodes
(ghost = 2 face centre - cell centre). Where the wall turns toward the fluid, that chord leaves the wall: across the
kink of this V wall it lies 245 um above the kink node, and the strip of fluid between the chord and the wall is in no
dual cell of the block. A parcel that reaches the chord there is inside its geometry cell and outside every dual cell,
with none beyond the edge it crossed: that is no gas-cell change, the geometry test (on in the wall row) ends the
trajectory at the wall, and until then the gas is the wall-row cell's sample at its nearest point.

Fixture (make_fixture.py): 20 x 24 x 1 cells, the wall y_w(x) = S |x - XK|, S = 0.1, XK = 0.05 m, the kink at a node;
vertical i-lines 5 mm apart, j-lines the wall shifted up, first row 10 um (aspect 500), growth 1.3. Faces 1, 2, 4 are
400, face 3 the 301 wall. Six NoDrag parcels move on straight lines from y = 8 mm toward the wall.

Checks:
  K0 the run took the planar single-layer path.
  K1 no parcel was given up (no net progress, stuck in cell, ...).
  K2 six exit rows, one per parcel, each through the 301 wall.
  K3 each exit point is the parcel's straight line met with the V wall, within TOL in x and y.
  K4 non-vacuity: the ghost chord over the exit point of parcels 1-4 lies at least MIN_DEPTH above the wall, i.e. each
     crossed the outer edge of the dual and travelled through the strip; over the exit point of parcels 5, 6 (the
     controls) it lies below the wall. The chord is computed from INPUT/solfile.tec's nodes as the solver places it.
"""
import configparser
import sys

LOG = "run_out.txt"
OUTLOC = "OUTPUT/outloc-A.dat"
SOLFILE = "INPUT/solfile.tec"

XK, S = 0.05, 0.1           # the wall: y = S |x - XK|
NI, NJ, NK = 21, 25, 2      # node counts of the slab
TOL = 2.0e-6                # exit point [m]: F12.6 prints and the ray-face intersection
MIN_DEPTH = 4.0e-5          # K4: the chord at least this far above the wall [m] (measured minimum 4.5e-5)
STRIP = (1, 2, 3, 4)
CONTROL = (5, 6)
GIVE_UP = ("no net progress", "stuck in cell", "Inner loop", "outer maxIter", "non-finite state", "marking gone")


def fail(msg):
    print(f"[FAIL] {msg}")
    return 1


def floats(cfg, key):
    return [float(v) for v in cfg.get("IGLOO-BC", key).split()]


def wall_hit(x0, y0, u, v):
    """The straight line (x0 + u t, y0 + v t) met with y = S |x - XK|: the first t > 0."""
    best = None
    for sgn in (1.0, -1.0):             # right branch y = S (x - XK), left branch y = -S (x - XK)
        den = v - sgn * S * u
        if den == 0.0:
            continue
        t = (sgn * S * (x0 - XK) - y0) / den
        x = x0 + u * t
        if t > 0.0 and sgn * (x - XK) >= 0.0 and (best is None or t < best[0]):
            best = (t, x, y0 + v * t)
    return best


def nodes():
    """Node (x, y) of the k = 0 plane, from the BLOCK-packed solfile: [i][j]."""
    vals = []
    with open(SOLFILE) as fh:
        for ln in fh:
            t = ln.split()
            if len(t) == 1:
                vals.append(float(t[0]))
    n = NI * NJ * NK
    xs, ys = vals[0:n], vals[n:2 * n]
    return [[(xs[j * NI + i], ys[j * NI + i]) for j in range(NJ)] for i in range(NI)]


def chord_depth(nd, x):
    """Height of the ghost chord above the wall at x: the dual wall row's outer edge joins the ghosts 2 fc - cc of
    the two wall faces whose centres bracket x (face centre = mean of its nodes, cell centre = mean of its 4 nodes
    in the k = 0 plane: the z extent does not move x, y)."""
    ghosts = []
    for i in range(NI - 1):
        fc = [(nd[i][0][c] + nd[i + 1][0][c]) / 2.0 for c in (0, 1)]
        cc = [(nd[i][0][c] + nd[i + 1][0][c] + nd[i][1][c] + nd[i + 1][1][c]) / 4.0 for c in (0, 1)]
        ghosts.append((2.0 * fc[0] - cc[0], 2.0 * fc[1] - cc[1]))
    for a, b in zip(ghosts, ghosts[1:]):
        if a[0] <= x <= b[0]:
            yc = a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0])
            return yc - S * abs(x - XK)
    return None


def main():
    rc = 0
    try:
        log = open(LOG).read()
    except FileNotFoundError:
        return fail(f"{LOG} not found -- did the solver run?")

    # K0 -- the 2D planar path
    if "2D path: planar single layer" not in log:
        rc |= fail("K0 the log does not report the planar single-layer path")

    # K1 -- nobody given up
    for marker in GIVE_UP:
        hits = [ln.strip() for ln in log.splitlines() if marker in ln]
        if hits:
            rc |= fail(f"K1 {len(hits)} parcel(s) given up ('{marker}'): {hits[0]}")

    cfg = configparser.ConfigParser(inline_comment_prefixes=(";",))
    cfg.read("input.ini")
    x0, y0, up, vp = floats(cfg, "x"), floats(cfg, "y"), floats(cfg, "up"), floats(cfg, "vp")

    rows = {}                           # outloc columns: X Y Z T |u| a mdot Af ID bc d
    try:
        for ln in open(OUTLOC):
            t = ln.split()
            if len(t) != 11:
                continue
            try:
                pid, row = int(t[8]), (float(t[0]), float(t[1]), int(t[9]))
            except ValueError:
                continue
            rows.setdefault(pid, []).append(row)
    except FileNotFoundError:
        return fail(f"{OUTLOC} not found -- did the solver run?")

    # K2 -- one 301 exit per parcel
    if sorted(rows) != list(range(1, len(x0) + 1)) or any(len(r) != 1 for r in rows.values()):
        rc |= fail(f"K2 exit rows per parcel {[(p, len(r)) for p, r in sorted(rows.items())]}, expected one for each "
                   f"of 1..{len(x0)}")

    nd = nodes()
    for p in range(1, len(x0) + 1):
        hit = wall_hit(x0[p - 1], y0[p - 1], up[p - 1], vp[p - 1])
        depth = chord_depth(nd, hit[1])
        # K4 -- the oracle's exit point is in the strip (1-4) or under a chord beyond the wall (5, 6)
        if p in STRIP and not (depth is not None and depth >= MIN_DEPTH):
            rc |= fail(f"K4 parcel {p}: the ghost chord at its wall point x={hit[1]:.6f} is {depth} m above the wall, "
                       f"not >= {MIN_DEPTH}: it never crosses the outer edge of the dual")
        if p in CONTROL and not (depth is not None and depth < 0.0):
            rc |= fail(f"K4 parcel {p}: the ghost chord at its wall point x={hit[1]:.6f} is {depth} m above the wall: "
                       f"not a control")
        if p not in rows:
            continue
        x, y, bc = rows[p][0]
        if bc != 301:
            rc |= fail(f"K2 parcel {p}: exit code {bc} at x={x:.6f} y={y:.6f}, expected the 301 wall at "
                       f"x={hit[1]:.6f} y={hit[2]:.6f} (chord {depth:.3e} m above it)")
            continue
        # K3 -- on its straight line, on the wall
        if abs(x - hit[1]) > TOL or abs(y - hit[2]) > TOL:
            rc |= fail(f"K3 parcel {p}: exit ({x:.6f}, {y:.6f}), expected ({hit[1]:.6f}, {hit[2]:.6f})")
        else:
            print(f"  [ok] parcel {p}: 301 exit at ({x:.6f}, {y:.6f}), chord {depth:+.3e} m above the wall there")

    if rc == 0:
        print("[PASS] wall-kink-ord2: every parcel reaches the wall, through the strip outside the dual where there is one")
    return rc


if __name__ == "__main__":
    sys.exit(main())

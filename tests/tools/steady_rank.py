#!/usr/bin/env python3
"""Steady block mode on a generated box (tests/mpi/steady-rank-*): a deck swept with a frozen gas at 1 rank and at n
ranks under its owner map, its 4-block twin at 1 rank and at 4 ranks (map 0,1,2,3), every run `blocksweep --gas
INPUT/solfile.tec --deposits --sweeps N` at 1 thread, each multi-rank run compared with the 1-rank run of the same mesh.

    from steady_rank import Case, run_case

A parcel handed over at a sweep's end continues on the receiver at the next sweep, so with a frozen gas the (K + 1)-th
sweep, K the most hand-overs of one trajectory, is the 1-rank sweep. Comparisons (each a FAIL line naming the rule):
  conv     every sweep s >= K + 1: the exit, scatter, snapshot, plane and injection files and the binary
           trajectories byte for byte; the text trajectories by tools/rank_compare.py (segments joined, exact); no
           rank's shard left; the deposits' dump by tools/deposit_check.py (counts exact, sums by their bound); the
           source field `source<tag>.tec` per cell: |v_n - v_1| <= the sum's bound (gas order 1: 2 g(n-1) A / (1 -
           g(n-1)), n and A the one-rank dump's for the cell and component; gas order 2: deposit_check.finalize_bound
           over the 8 octants) + half a unit of the printed digit + 2 u |v| (the print rule), g(k) = k u / (1 - k u),
           u = 2^-53; the Eulerian fields `euler<f><tag>.tec`, when the deck writes them, per cell and variable by
           the Eulerian tally's bound (compare_eul); a deck that mollifies (Case.mollify) compares neither per cell
  K        the rule: a parcel is handed over each time its path enters a block of another owner (a first row in
           another owner's block than its pin block's: the time-0 hand-over; a child carries its parent's hand-overs
           before its birth), one hand-over per sweep, so the sweeps from K + 1 on, K the most hand-overs of one
           parcel, are the 1-rank sweep. K is computed from the 1-rank trajectories and the owner map (handovers) and
           must equal the deck's stated K. Each sweep s <= K at n ranks, per parcel with h hand-overs: its text
           trajectory (segments joined) is the 1-rank one if h < s, else exactly the 1-rank rows before the row that
           opens its (s + 1)-th segment (the receiver writes that row); its exit and snapshot rows are present
           exactly when the 1-rank file holds them and h < s; sweep K differs
  witness  the n-rank run's last ` [IGLOO] block mode: parcels handed over <h> (stages 0, events 0, sweeps <c>), the
           most of one parcel <m>` line: m = K (the rule's K where it runs), h = c and c >= S, S the sum over every
           trajectory file of the run of each parcel image's largest segment (a lower bound: a segment without rows
           writes no zone); S > 0 asserted (Case.need_segments); the 1-rank runs print no such line
Every n-rank run asserts the rank witness (`MPI ranks = <n>`) and exits 0."""
import copy
import decimal
import math
import os
import re
import shutil
import subprocess
import sys

TOOLS = os.path.dirname(os.path.abspath(__file__))
TESTS = os.path.dirname(TOOLS)
sys.path.insert(0, TOOLS)
import block_run  # noqa: E402
import datcols  # noqa: E402
import deposit_check  # noqa: E402

U = 2.0 ** -53
WITNESS = re.compile(r"\[IGLOO\] block mode: parcels handed over (\d+) \(stages (\d+), events (\d+), sweeps (\d+)\)")
MOST = re.compile(r"\[IGLOO\] block mode: parcels handed over \d+ \(stages \d+, events \d+, sweeps \d+\), the most of "
                  r"one parcel (\d+)")
SHARED = re.compile(r"\[IGLOO\] block mode: particle-file items sharing a parcel key: (\d+)")
STREAM = re.compile(r"^(?P<kind>trajectories|outloc|scatter|snapshot|planes|injection)-(?P<mat>[^.]+?)"
                    r"(?P<tag>-sweep\d+)?\.(?P<ext>dat|bin)$")
TIMEOUT = 600
TOLL = 9.999999682655225e-21   # variables.f90 toll = 1e-20, a default-real literal: the Eulerian division's branch


def g(k):
    return k * U / (1.0 - k * U) if k > 0 else 0.0


def unit(tok):
    return float(decimal.Decimal(1).scaleb(decimal.Decimal(tok).as_tuple().exponent))


class Case:
    """A deck: the template case's input.ini (a directory under tests/) with its replacements and additions, the
    generator options beyond --blocks, the owner map of its own mesh, gas order, sweeps, K, the stored INPUT files
    copied from the template (beside make_box_case.py's), the driver's extra options."""

    def __init__(self, name, template, blocks, owner, order, sweeps, K, K4, gen=(), replace=(), add="",
                 copy=("phase.txt", "properties.dat"), drv_args=(), mollify=False, need_segments=True, folder=None,
                 k_rule=True, pin_block=1, lx=0.15, bounds=None, born=(), make=None, parents=None, handed=None,
                 ref_sweeps=None):
        self.name, self.template, self.blocks, self.owner, self.order = name, template, blocks, owner, order
        self.folder = folder or name
        self.k_rule, self.pin_block, self.lx = k_rule, pin_block, lx
        # bounds: the blocks' x boundaries, or {blocks: boundaries} (default equal slabs of lx); born: materials whose
        # parcels start on the owner of their first row (births); make: make(dd, blocks) in place of the generator
        self.bounds, self.born, self.make = bounds, tuple(born), make
        # parents: {material: its parents' material} (a burnout residue's), default each material its own
        self.parents = dict(parents or {})
        # handed: the hand-over count the deck states for its own mesh where the rule is not applied
        self.handed = handed
        # ref_sweeps: a 1-rank leg runs this many sweeps (at least 2) and its last one stands for the later ones
        # (ref_extend); None: every sweep
        if ref_sweeps is not None and ref_sweeps < 2:
            raise SystemExit("[FAIL] %s: ref_sweeps %r: a 1-rank leg needs 2 sweeps at least" % (name, ref_sweeps))
        self.ref_sweeps = ref_sweeps
        # gen: the generator's arguments, or {blocks: arguments}
        self.sweeps, self.K, self.K4, self.replace, self.add = sweeps, K, K4, replace, add
        self.gen = {b: list(v) for b, v in gen.items()} if isinstance(gen, dict) else list(gen)
        self.copy, self.drv_args, self.mollify, self.need_segments = copy, list(drv_args), mollify, need_segments


def ini_text(case):
    s = open(os.path.join(TESTS, case.template, "input.ini")).read()
    for old, new in case.replace:
        if s.count(old) != 1:
            raise SystemExit("[FAIL] %s: the template input.ini holds %r %d times" % (case.name, old, s.count(old)))
        s = s.replace(old, new)
    return s + case.add


def make_deck(dd, case, blocks):
    shutil.rmtree(dd, ignore_errors=True)
    os.makedirs(os.path.join(dd, "OUTPUT"))
    if case.make:
        case.make(dd, blocks)
        open(os.path.join(dd, "input.ini"), "w").write(ini_text(case))
        return
    subprocess.check_call([sys.executable, "-B", os.path.join(TOOLS, "make_box_case.py"), os.path.join(dd, "INPUT"),
                           "--blocks", str(blocks)] + (case.gen[blocks] if isinstance(case.gen, dict) else case.gen),
                          stdout=subprocess.DEVNULL)
    for f in case.copy:
        shutil.copy(os.path.join(TESTS, case.template, "INPUT", f), os.path.join(dd, "INPUT"))
    open(os.path.join(dd, "input.ini"), "w").write(ini_text(case))


def leg(case, mpiexec, flag, drv, tag, blocks, nranks, owner, root, extra=(), threads=1, timeout=TIMEOUT):
    dd = os.path.join(root, tag)
    make_deck(dd, case, blocks)
    ref = case.ref_sweeps if (owner is None and case.ref_sweeps and case.ref_sweeps < case.sweeps and
                              "--gas-ramp" not in extra) else None
    args = [drv] + (["--owner", owner] if owner else []) + ["--gas", "INPUT/solfile.tec", "--deposits"] + \
        case.drv_args + list(extra) + ["--sweeps", str(ref or case.sweeps)]
    rc, text = block_run.launch(mpiexec, flag, nranks if owner else 0, args, dd, "run", timeout=timeout,
                                threads=threads)
    lg = dict(dir=dd, rc=rc, text=text, nranks=nranks if owner else 1, blocks=blocks, tag=tag, owner=owner)
    if ref and rc == 0:
        lg["ref"] = (ref,) + ref_extend(dd, text, ref, case.sweeps)
    return lg


def ref_extend(dd, text, ref, sweeps):
    """A 1-rank leg run for ref sweeps stands for sweeps: a 1-rank steady sweep on a fixed gas repeats the one before
    it, so its files of sweep ref must be those of sweep ref - 1 byte for byte (the deposits dump but its SWEEP line;
    root's scatter quantum lines as text), and sweep ref writes every file sweep ref - 1 wrote; then they are copied to
    the names of sweeps ref + 1 to sweeps.
    (files compared, those that differ): the caller fails on any."""
    out = os.path.join(dd, "OUTPUT")
    pre, cur = sweep_tag(ref - 1), sweep_tag(ref)
    rx = re.compile(r"^(?P<stem>.+?)%s(?P<ext>\.[A-Za-z0-9]+)$" % re.escape(cur))
    bad, n = [], 0
    for f in sorted(os.listdir(out)):
        m = rx.match(f)
        if not m or re.search(r"\.rank\d+\.", f):
            continue
        n += 1
        prev = os.path.join(out, m.group("stem") + pre + m.group("ext"))
        if not (os.path.isfile(prev) and same_bytes(prev, os.path.join(out, f))):
            bad.append(f)
            continue
        for s in range(ref + 1, sweeps + 1):
            shutil.copyfile(os.path.join(out, f), os.path.join(out, m.group("stem") + sweep_tag(s) + m.group("ext")))
    # a file sweep ref - 1 wrote and sweep ref did not
    rp = re.compile(r"^(?P<stem>.+?)%s(?P<ext>\.[A-Za-z0-9]+)$" % re.escape(pre))
    for f in sorted(os.listdir(out)):
        m = rp.match(f)
        if not m or re.search(r"\.rank\d+\.", f) or f.startswith("deposits-") or \
                (not pre and re.search(r"-sweep\d+\.[A-Za-z0-9]+$", f)):
            continue
        if not os.path.isfile(os.path.join(out, m.group("stem") + cur + m.group("ext"))):
            n += 1
            bad.append("%s (sweep %d wrote none)" % (f, ref))

    def dump(s):
        p = os.path.join(out, "deposits-%d.txt" % s)
        return open(p).read().split("\n", 1) if os.path.isfile(p) else None
    da, db = dump(ref - 1), dump(ref)
    if da is not None or db is not None:
        n += 1
        if da is None or db is None or da[0] != "SWEEP %d" % (ref - 1) or db[0] != "SWEEP %d" % ref or da[1] != db[1]:
            bad.append("deposits-%d.txt" % ref)
        else:
            for s in range(ref + 1, sweeps + 1):
                open(os.path.join(out, "deposits-%d.txt" % s), "w").write("SWEEP %d\n" % s + db[1])
    q = quanta(text)
    if q:
        n += 1
        k = len(q) // ref
        if k * ref != len(q) or q[(ref - 2) * k:(ref - 1) * k] != q[(ref - 1) * k:]:
            bad.append("the scatter quantum lines")
    return n, bad


def ref_check(a, fails, label=""):
    """A 1-rank leg that ran fewer sweeps than it stands for: its last sweep the one before it (ref_extend); once per
    leg, called as soon as the leg has run (before any other leg's exit is judged)."""
    if "ref" not in a or a.get("ref_done"):
        return
    a["ref_done"] = True
    ref, n, bad = a["ref"]
    print("  %s1-rank leg %s: %d sweeps run, sweep %d = sweep %d in %d of %d files" % (label, a["tag"], ref, ref,
                                                                                  ref - 1, n - len(bad), n))
    if bad or not n:
        fails.append("%s1-rank leg %s: sweep %d differs from sweep %d: %s" % (label, a["tag"], ref, ref - 1, bad[:4]))


def sweep_tag(s):
    return "" if s == 1 else "-sweep%d" % (s - 1)


def streams(d, s):
    """{file name: (kind, ext)} of the particle streams of sweep s in OUTPUT/ of d."""
    out = {}
    for f in sorted(os.listdir(os.path.join(d, "OUTPUT"))):
        m = STREAM.match(f)
        if m and (m.group("tag") or "") == sweep_tag(s):
            out[f] = (m.group("kind"), m.group("ext"))
    return out


def tec_cells(path):
    """{(block, i, j, k, v): token} of the cell-centred values of a source field (ORION ASCII: a VARIABLES line, a
    ZONE line per block with I, J, K and VARLOCATION, then every variable's values in block order), v = 1, 2, ...
    the cell-centred variables in order; and their count."""
    out, zone, vals, ncell = {}, None, [], 0

    def close():
        if zone is None:
            return
        b, I, J, K, cen, nvar = zone
        ni, nj, nk = max(I - 1, 1), max(J - 1, 1), max(K - 1, 1)
        nn, nc = I * J * K, ni * nj * nk
        pos, v = 0, 0
        for x in range(1, nvar + 1):
            if x in cen:
                v += 1
                for c in range(nc):
                    out[(b, c % ni + 1, (c // ni) % nj + 1, c // (ni * nj) + 1, v)] = vals[pos + c]
                pos += nc
            else:
                pos += nn
    nvar, nb = 0, 0
    for line in open(path):
        st = line.strip()
        if not st:
            continue
        up = st.upper()
        if up.startswith("VARIABLES"):
            nvar = len(st.split("=", 1)[1].replace(",", " ").split())
        elif up.startswith("ZONE"):
            close()
            nb += 1
            dims = [int(re.search(r'\b%s\s*=\s*(\d+)' % d, st).group(1)) for d in ("I", "J", "K")]
            m = re.search(r"\[(\d+)-(\d+)\]\s*=\s*CELLCENTERED", st, re.I)
            cen = set(range(int(m.group(1)), int(m.group(2)) + 1))
            ncell = len(cen)
            zone, vals = [nb] + dims + [cen, nvar], []
        else:
            vals.extend(st.split())
    close()
    return out, ncell


def same_bytes(a, b):
    return open(a, "rb").read() == open(b, "rb").read()


def compare_tec(case, a, b, s, label, fails):
    """The source field of sweep s of legs a (1 rank) and b, per cell, by the dump of a."""
    fa = os.path.join(a["dir"], "OUTPUT", "source%s.tec" % sweep_tag(s))
    fb = os.path.join(b["dir"], "OUTPUT", "source%s.tec" % sweep_tag(s))
    if not (os.path.isfile(fa) and os.path.isfile(fb)):
        fails.append("%s conv sweep %d: source%s.tec missing (%s, %s)" % (label, s, sweep_tag(s), os.path.isfile(fa),
                                                                         os.path.isfile(fb)))
        return
    if case.mollify:
        return
    dump = deposit_check.read_dump(os.path.join(a["dir"], "OUTPUT", "deposits-%d.txt" % s))
    cells = dump[-1][1] if dump else {}
    nsm = max((c for (_, _, _, _, c) in cells), default=4) - 4
    ta, na = tec_cells(fa)
    tb, nb = tec_cells(fb)
    if sorted(ta) != sorted(tb) or na != nb:
        fails.append("%s conv sweep %d source.tec: the cells or variables differ" % (label, s))
        return
    nm = na - 4
    twoD = max(k for (_, _, _, k, _) in ta) == 1
    worst, ndiff = 0.0, 0
    for key in sorted(ta):
        if ta[key] == tb[key]:
            continue
        ndiff += 1
        bl, i, j, k, v = key
        c = v if v <= nm else nsm + v - nm
        x, y = float(ta[key]), float(tb[key])
        if not (math.isfinite(x) and math.isfinite(y)):
            fails.append("%s conv sweep %d source.tec block %d cell (%d, %d, %d) var %d: %s against %s (not finite)"
                         % (label, s, bl, i, j, k, v, tb[key], ta[key]))
            continue
        if case.order == 1:
            n, S, A = cells.get((bl, i, j, k, c), (0, 0.0, 0.0))
            bound = 2 * g(n - 1) * A / (1 - g(n - 1)) if n > 0 else 0.0
        else:
            bound = deposit_check.finalize_bound(cells, bl, i, j, k, c, twoD)
        big = max(abs(x), abs(y))
        bound += 0.5 * unit(ta[key] if abs(x) >= abs(y) else tb[key]) + 2 * U * big
        if not abs(x - y) <= bound:
            fails.append("%s conv sweep %d source.tec block %d cell (%d, %d, %d) var %d: %s against %s (bound %.3e)"
                         % (label, s, bl, i, j, k, v, tb[key], ta[key], bound))
        elif bound > 0:
            worst = max(worst, abs(x - y) / bound)
    print("  %s sweep %d source.tec: %d cells x vars, %d printed differently, worst difference/bound %.3f" %
          (label, s, len(ta), ndiff, worst))


def eunit(tok):
    """The last printed digit of an Eulerian field token; 0 for a printed zero (the E format writes a nonzero value
    normalised: a zero token is the value 0)."""
    return 0.0 if float(tok) == 0.0 else unit(tok)


def eul_files(d, s):
    """The Eulerian field files euler<family><tag>.tec of sweep s in OUTPUT/ of d."""
    return sorted(f for f in os.listdir(os.path.join(d, "OUTPUT"))
                  if re.match(r"euler\d+%s\.tec$" % re.escape(sweep_tag(s)), f))


def cp_constant(d):
    """Every Cp of the leg's INPUT/properties.dat alike (the finalize then divides; a varying cp inverts the table)."""
    cp, col = set(), None
    for line in open(os.path.join(d, "INPUT", "properties.dat")):
        st = line.strip()
        if st.upper().startswith("VARIABLES"):
            col = [c.strip() for c in re.findall(r'"([^"]*)"', st)].index("Cp")
        elif col is not None and st and (st[0].isdigit() or st[0] in "-+."):
            cp.add(st.split()[col])
    return len(cp) == 1


# the Eulerian fields' variables (euler_orion's order) and each one's slot in an EUA line (density, number, momentum
# 3, energy)
EUL_VARS = ("rho", "u", "v", "w", "T", "n")
EUL_SLOT = (0, 2, 3, 4, 5, 1)


def compare_eul(case, a, b, s, label, fails):
    """The Eulerian fields of sweep s of legs a (1 rank) and b, per cell and variable, by the tally of a (blocksweep
    --deposits: EULN N, the sweep's Eulerian deposits; EUA, per cell the |d| sum A of each numerator as the finalize
    leaves it before the division). The bound:
      numerators (density, number, momentum, energy): the same deposits summed in another order, at most N terms;
        at gas order 2 then merged over a vertex class (non-negative weights, at most N members holding a deposit)
        and averaged over the 8 octants (non-negative weights), each step rounded: |R_n - R_1| <= d = G A,
        G = 2 g(k) / (1 - g(k)), k = 2 N + 10 (N - 1 for the sum, N + 1 for the merge, 9 for the average; the tally
        takes the same steps, so A is the exact chain's within its own rounding)
      density and number print R: |p_n - p_1| <= d + h_1/2 + h_n/2, h a token's last digit (0 for a printed zero)
      velocity and temperature = R / rho (a constant cp, refused otherwise) where rho > toll, else 0: with
        rho_lo = rho_1 - h/2 - d_rho > toll (else rho_1 + h/2 + d_rho <= toll and both are 0, or the branch is
        undecided: FAIL), r = (|p_1| + h_1/2) / (1 - u), q = (d + r d_rho) / rho_lo:
        |x_n - x_1| <= q (1 + u) + 2 u r + h_1/2 + h_n/2 (each leg rounds its own division)
    Printed per family: the cells, those printed differently, the largest |diff|/bound of each variable (over every
    cell, the failing ones too), the cells with a nonzero density on each rank of b's map and those with none.
    Non-vacuity: each rank holds a cell with a nonzero density, and a cell holds none unless the deck's parcels fill
    every cell (case.eul_empty false). Returns the files compared."""
    fa, fb = eul_files(a["dir"], s), eul_files(b["dir"], s)
    if fa != fb:
        fails.append("%s conv sweep %d: Eulerian fields %r at one rank, %r at n ranks" % (label, s, fa, fb))
        return 0
    if not fa:
        return 0
    if case.mollify:
        print("  %s sweep %d euler: mollified, not compared per cell" % (label, s))
        return 0
    if not cp_constant(a["dir"]):
        fails.append("%s conv sweep %d euler: a varying cp (the temperature's bound is not derived)" % (label, s))
        return 0
    n1, tal = deposit_check.read_eul(os.path.join(a["dir"], "OUTPUT", "deposits-%d.txt" % s))
    nn, _ = deposit_check.read_eul(os.path.join(b["dir"], "OUTPUT", "deposits-%d.txt" % s))
    if n1 is None or nn is None or n1 != nn:
        fails.append("%s conv sweep %d euler: %s Eulerian deposits at one rank, %s at n ranks" % (label, s, n1, nn))
        if n1 is None:
            return 0
    k = 2 * n1 + 10
    G = 2.0 * g(k) / (1.0 - g(k))
    own = [int(x) for x in (b["owner"] or "0").split(",")]
    for f in fa:
        fam = int(re.match(r"euler(\d+)", f).group(1))
        ta, _ = tec_cells(os.path.join(a["dir"], "OUTPUT", f))
        tb, _ = tec_cells(os.path.join(b["dir"], "OUTPUT", f))
        if sorted(ta) != sorted(tb):
            fails.append("%s conv sweep %d %s: the cells or variables differ" % (label, s, f))
            continue
        cells = sorted(set(key[:4] for key in ta))
        worst, ndiff, nfail, empty = [0.0] * 6, 0, 0, 0
        held = {r_: [0, 0] for r_ in sorted(set(own))}
        for cell in cells:
            r_ = own[cell[0] - 1]
            held[r_][1] += 1
            t1 = ta[cell + (1,)]
            if float(t1) != 0.0:
                held[r_][0] += 1
            else:
                empty += 1
            A = tal.get((fam,) + cell)
            if A is None:
                nfail += 1
                fails.append("%s conv sweep %d %s: no tally for block %d cell %r" % (label, s, f, cell[0], cell[1:]))
                continue
            p1 = float(t1)
            drho = G * A[0]
            lo, hi = p1 - 0.5 * eunit(t1) - drho, p1 + 0.5 * eunit(t1) + drho
            if not (lo > TOLL or hi <= TOLL):
                nfail += 1
                fails.append("%s conv sweep %d %s block %d cell %r: density %s within its bound %.3e of toll" %
                             (label, s, f, cell[0], cell[1:], t1, drho))
                continue
            for v in range(1, 7):
                x1t, xnt = ta[cell + (v,)], tb[cell + (v,)]
                if x1t == xnt:
                    continue
                ndiff += 1
                x1, xn = float(x1t), float(xnt)
                if not (math.isfinite(x1) and math.isfinite(xn)):
                    nfail += 1
                    worst[v - 1] = float("inf")
                    fails.append("%s conv sweep %d %s block %d cell %r %s: %s against %s (not finite)" %
                                 (label, s, f, cell[0], cell[1:], EUL_VARS[v - 1], xnt, x1t))
                    continue
                hh = 0.5 * eunit(x1t) + 0.5 * eunit(xnt)
                dv = G * A[EUL_SLOT[v - 1]]
                if v in (1, 6):
                    bound = dv + hh
                elif lo > TOLL:
                    r = (abs(x1) + 0.5 * eunit(x1t)) / (1.0 - U)
                    q = (dv + r * drho) / lo
                    bound = q * (1.0 + U) + 2.0 * U * r + hh
                else:
                    bound = 0.0
                d = abs(xn - x1)
                worst[v - 1] = max(worst[v - 1], d / bound if bound > 0 else float("inf"))
                if not d <= bound:
                    nfail += 1
                    if nfail <= 6:
                        fails.append("%s conv sweep %d %s block %d cell %r %s: %s against %s, |diff| %.3e, bound "
                                     "%.3e" % (label, s, f, cell[0], cell[1:], EUL_VARS[v - 1], xnt, x1t, d, bound))
        if nfail > 6:
            fails.append("%s conv sweep %d %s: %d cells x variables beyond their bound in all" % (label, s, f, nfail))
        side = ", ".join("rank %d %d of %d" % (r_, h_[0], h_[1]) for r_, h_ in sorted(held.items()))
        print("  %s sweep %d %s: %d cells x 6, %d printed differently, %d beyond the bound (N = %d, G = %.3e); "
              "largest |diff|/bound %s; cells with a nonzero density: %s; with none: %d" %
              (label, s, f, len(cells), ndiff, nfail, n1, G,
               " ".join("%s %.3g" % (EUL_VARS[i], worst[i]) for i in range(6)), side, empty))
        if any(h_[0] == 0 for h_ in held.values()) or (empty == 0 and getattr(case, "eul_empty", True)):
            fails.append("%s conv sweep %d %s: a rank without a nonzero density or no empty cell (%s; %d empty)" %
                         (label, s, f, side, empty))
    return len(fa)


def differing(a, b, s):
    """The particle files of sweep s that differ between legs a and b by the conv rules, and the rank_compare lines."""
    sa, sb = streams(a["dir"], s), streams(b["dir"], s)
    out = sorted(set(sa) ^ set(sb))
    texts = []
    for f in sorted(set(sa) & set(sb)):
        kind, ext = sa[f]
        if kind == "trajectories" and ext == "dat":
            p = subprocess.run([sys.executable, "-B", os.path.join(TOOLS, "rank_compare.py"),
                                os.path.join(a["dir"], "OUTPUT"), os.path.join(b["dir"], "OUTPUT"),
                                "--files", "^%s$" % re.escape(f)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            t = p.stdout.decode()
            texts += [ln for ln in t.splitlines() if ln.strip()]
            if p.returncode != 0:
                out.append(f)
        elif not same_bytes(os.path.join(a["dir"], "OUTPUT", f), os.path.join(b["dir"], "OUTPUT", f)):
            out.append(f)
    return out, texts, sa


def segments_sum(d):
    """S: over every text trajectory file of OUTPUT/, each parcel's largest segment (over its images), summed."""
    tot = 0
    for f in os.listdir(os.path.join(d, "OUTPUT")):
        m = STREAM.match(f)
        if not (m and m.group("kind") == "trajectories" and m.group("ext") == "dat"):
            continue
        best = {}
        for line in open(os.path.join(d, "OUTPUT", f)):
            if not line.lstrip().upper().startswith("ZONE"):
                continue
            t = re.search(r'T\s*=\s*"([^"]*)"', line)
            if not t:
                continue
            key, sg = datcols.parcel(t.group(1)), datcols.segment(t.group(1))
            if key is not None:
                best[key[:4]] = max(best.get(key[:4], 0), sg)
        tot += sum(best.values())
    return tot


def joined(path):
    """{(material, group, ID, parent): [row, ...]} of a text trajectory file, a parcel's images in order and each
    image's segments joined in file order, and the column names."""
    img, key, cols = {}, None, []
    for line in open(path):
        st = line.strip()
        if not st:
            continue
        if st.lower().startswith("variables"):
            cols = re.findall(r'"([^"]*)"', st)
        elif st.upper().startswith("ZONE"):
            t = re.search(r'T\s*=\s*"([^"]*)"', st)
            key = datcols.parcel(t.group(1)) if t else None
            if key is not None:
                img.setdefault(key, [])
        elif key is not None:
            img[key].append(st)
    out = {}
    for key in sorted(img, key=lambda k: (k[:4], k[4])):
        out.setdefault(key[:4], []).extend(img[key])
    return out, cols


def handovers(case, a, blocks, owner):
    """{(material, parcel key): (h, at)} from leg a's (1 rank) last-sweep text trajectories and the owner map: h the
    parcel's hand-overs (those of its parent before its birth included), at[q] the index of the row that opens its
    (j + q + 1)-th segment, j the parent's. A row is the owner's of the block its path runs through after it (the rows
    lie on faces; the last row: before it; a box's blocks are equal slabs along x; a 201 wrap's face row: the block
    before the wrap, the re-entry cell's row written after it). An injected parcel starts on its pin block's owner
    (a first row in another owner's block: the time-0 hand-over), a child on its parent's owner.
    Domain: rows per cell crossing (`print-dcell`), every rank face crossed along +x only (a 201 wrap's jump along x
    apart), no first or last row on a rank face (within 1e-5 of the box length: a printed row is rounded). Outside it
    the count is wrong (a row before a face written by distance is given to the block after it; a dip back across a
    face gives two rows on the face; a point on a face is the lower block's in the code; a path whose last row lies
    on a face, a burnout past it writing none, goes on in a block no row shows), so the tool refuses those inputs
    (SystemExit)."""
    own = [int(x) for x in owner.split(",")]
    dcell = any(re.match(r"\s*print-dcell\s*=", ln) for ln in open(os.path.join(a["dir"], "input.ini")))
    if not dcell:
        raise SystemExit("[FAIL] %s: the hand-over rule needs a row per cell crossing (print-dcell)" % case.name)
    bnd = (case.bounds.get(blocks) if isinstance(case.bounds, dict) else case.bounds) or \
        [case.lx * i / blocks for i in range(1, blocks)]

    def owner_at(x):
        return own[sum(1 for v in bnd if x >= v)]

    def owners(xs):
        if len(xs) == 1:
            return [owner_at(xs[0])]
        mid = [0.5 * (u + v) for u, v in zip(xs, xs[1:])]
        # a 201 wrap along x (the rows jump by more than half the box): the face row is the block's before the wrap,
        # the re-entry row by its midpoint
        for i in range(len(mid)):
            if abs(xs[i + 1] - xs[i]) > 0.5 * case.lx:
                mid[i] = mid[i - 1] if i > 0 else xs[i]
        return [owner_at(m) for m in mid + mid[-1:]]
    tag = sweep_tag(case.sweeps)
    paths = {}
    for f in sorted(os.listdir(os.path.join(a["dir"], "OUTPUT"))):
        m = STREAM.match(f)
        if not (m and m.group("kind") == "trajectories" and m.group("ext") == "dat" and (m.group("tag") or "") == tag):
            continue
        rows, cols = joined(os.path.join(a["dir"], "OUTPUT", f))
        ix = cols.index("X")
        for key, rs in rows.items():
            paths[(m.group("mat"), key)] = [float(r.split()[ix]) for r in rs]
    byid = {(mat, key[1], key[2]): (mat, key) for (mat, key) in paths}
    memo = {}

    def walk(pk):
        """(j, at, the owner of each row)."""
        if pk in memo:
            return memo[pk]
        mat, key = pk
        xs = paths[pk]
        tol = 1.e-5 * case.lx
        for v in bnd:
            if abs(xs[0] - v) <= tol:
                raise SystemExit("[FAIL] %s: parcel %r starts on the rank face x = %r" % (case.name, key[:3], v))
            if len(xs) > 1 and abs(xs[-1] - v) <= tol:
                raise SystemExit("[FAIL] %s: parcel %r ends on the rank face x = %r" % (case.name, key[:3], v))
            n = sum(1 for u, w in zip(xs, xs[1:]) if abs(w - u) <= 0.5 * case.lx and u >= v > w)
            if n:
                raise SystemExit("[FAIL] %s: parcel %r crosses the rank face x = %r back (%d times)" %
                                 (case.name, key[:3], v, n))
        ow = owners(xs)
        if key[3] == 0:
            prev, j = (ow[0] if mat in case.born else own[case.pin_block - 1]), 0
        else:
            pm = case.parents.get(mat, mat)
            if pm == mat:
                par = byid.get((mat, key[1], key[3]))
            else:
                cand = [p for (m_, _, i_), p in byid.items() if m_ == pm and i_ == key[3]]
                par = cand[0] if len(cand) == 1 else None
            if par is None:
                raise SystemExit("[FAIL] %s: child %r has no parent path in the 1-rank file" % (case.name, key))
            pj, pat, pow_ = walk(par)
            px = paths[par]
            r = max([i for i, x in enumerate(px) if x <= xs[0]] or [0])
            prev, j = pow_[r], pj + sum(1 for i in pat if i <= r)
        at = []
        for i, o in enumerate(ow):
            if o != prev:
                at.append(i)
            prev = o
        memo[pk] = (j, at, ow)
        return memo[pk]
    out = {}
    for pk in paths:
        j, at, _ = walk(pk)
        out[pk] = (j + len(at), j, at, len(paths[pk]))
    return out


def ids_of(path):
    """The IDs of the parcel rows of a text exit or snapshot file."""
    cols, ids = None, []
    for line in open(path):
        w = line.split()
        if not w:
            continue
        if w[0].lower().startswith("variables"):
            cols = [c.strip() for c in re.findall(r'"([^"]*)"', line)]
        elif cols and "ID" in cols and len(w) == len(cols) and w[0][0] in "-0123456789.":
            ids.append(int(float(w[cols.index("ID")])))
    return ids


def check_k(case, a, b, K, fails):
    """The hand-over rule for the sweeps up to K (see the module's docstring)."""
    label = "%d ranks (%d blocks)" % (b["nranks"], b["blocks"])
    hv = handovers(case, a, b["blocks"], b["owner"])
    kp = max(v[0] for v in hv.values()) if hv else 0
    print("  %s K: %d parcel paths, hand-overs per parcel %s, K = %d (stated %d)" %
          (label, len(hv), sorted(set(v[0] for v in hv.values())), kp, K))
    if kp != K:
        fails.append("%s K: the paths and the map give K = %d, the deck states %d" % (label, kp, K))
    for s in range(1, K + 1):
        seen = {"trajectories": [0, 0], "outloc": [0, 0], "snapshot": [0, 0]}
        nbad = 0
        for f in sorted(os.listdir(os.path.join(b["dir"], "OUTPUT"))):
            m = STREAM.match(f)
            if not (m and m.group("ext") == "dat" and (m.group("tag") or "") == sweep_tag(s)
                    and m.group("kind") in seen):
                continue
            mat, kind = m.group("mat"), m.group("kind")
            fa, fb = os.path.join(a["dir"], "OUTPUT", f), os.path.join(b["dir"], "OUTPUT", f)
            if kind == "trajectories":
                ra, _ = joined(fa)
                rb, _ = joined(fb)
                for key, rows in ra.items():
                    h, j, at, n = hv.get((mat, key), (0, 0, [], len(rows)))
                    want = n if h < s else (0 if s <= j else at[s - j - 1])
                    got = rb.get(key, [])
                    seen[kind][0 if h < s else 1] += 1
                    if len(got) != want or got != rows[:want]:
                        nbad += 1
                        if nbad <= 3:
                            fails.append("%s K sweep %d %s parcel %r (%d hand-overs): %d rows, the rule %d of %d" %
                                         (label, s, f, key[:3], h, len(got), want, n))
                extra = sorted(set(rb) - set(ra))
                if extra:
                    nbad += 1
                    fails.append("%s K sweep %d %s: parcels the 1-rank run lacks %r" % (label, s, f, extra[:3]))
            else:
                hid = {key[2]: v[0] for (mt, key), v in hv.items() if mt == mat}
                ia = ids_of(fa) if os.path.isfile(fa) else []
                want = sorted(i for i in ia if hid.get(i, 0) < s)
                got = sorted(ids_of(fb))
                seen[kind] = [len(want), len(ia) - len(want)]
                if got != want:
                    nbad += 1
                    fails.append("%s K sweep %d %s: rows of %d parcels, the rule %d (%r / %r)" %
                                 (label, s, f, len(got), len(want), got[:6], want[:6]))
        print("  %s K sweep %d: trajectories %d whole, %d cut at their sweep's rank face; exit %d present, %d held; "
              "snapshot %d present, %d held: %s" % ((label, s) + tuple(seen["trajectories"]) + tuple(seen["outloc"]) +
                                                    tuple(seen["snapshot"]) + ("as the rule says" if not nbad else
                                                                               "NOT as the rule says",)))
    return hv


def witness_count(hv, sweeps):
    """The hand-overs of sweeps 1..sweeps: per sweep s and parcel, those q with j < q <= min(h, s), j its parent's."""
    return sum(max(0, min(h, s) - j) for (h, j, _, _) in hv.values() for s in range(1, sweeps + 1))


def quanta(text):
    """The scatter quantum lines root prints, one per material and sweep (the scatter pre-pass's sums over ranks)."""
    return [ln.split(">>", 1)[1].strip() for ln in text.splitlines() if ">> scatter cloud [" in ln]


def compare(case, a, b, K, fails):
    """Leg b (n ranks) against leg a (1 rank, the same mesh)."""
    label = "%d ranks (%d blocks)" % (b["nranks"], b["blocks"])
    ref_check(a, fails, label + " ")
    hv = check_k(case, a, b, K, fails) if case.k_rule else None
    qa, qb = quanta(a["text"]), quanta(b["text"])
    if "ref" in a and qa:
        k = len(qa) // a["ref"][0]
        qa = qa + qa[-k:] * (case.sweeps - a["ref"][0])
    print("  %s scatter quantum: %d lines, %s (first: %s)" % (label, len(qb), "every one the 1-rank line" if qa == qb
                                                              else "DIFFER", (qb or [""])[0][:60]))
    if qa != qb:
        fails.append("%s: the scatter quantum lines differ from the 1-rank run's: %r against %r" %
                     (label, qb[:1], qa[:1]))
    for s in range(1, case.sweeps + 1):
        bad, texts, sa = differing(a, b, s)
        if s <= K:
            print("  %s sweep %d (K = %d): %d of %d particle files differ from the 1-rank sweep" % (label, s, K,
                                                                                               len(bad), len(sa)))
            if s == K and not bad:
                fails.append("%s K: sweep %d equals the 1-rank sweep: no parcel was handed over" % (label, s))
            continue
        print("  %s sweep %d: %d particle files, %d differ %s" % (label, s, len(sa), len(bad), bad[:6]))
        for t in texts:
            if "FAIL" in t:
                print("    " + t[:220])
        if not sa:
            fails.append("%s conv sweep %d: no particle file" % (label, s))
        for f in bad:
            fails.append("%s conv sweep %d: %s differs from the 1-rank file" % (label, s, f))
        p = subprocess.run([sys.executable, "-B", os.path.join(TOOLS, "deposit_check.py"),
                            os.path.join(a["dir"], "OUTPUT", "deposits-%d.txt" % s),
                            os.path.join(b["dir"], "OUTPUT", "deposits-%d.txt" % s)],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        out = p.stdout.decode().strip().splitlines()
        print("  %s sweep %d deposit_check: %s" % (label, s, (out or [""])[-1][:200]))
        if p.returncode != 0:
            fails.append("%s conv sweep %d deposit_check: %s" % (label, s, [ln for ln in out if "FAIL" in ln][:3]))
        compare_tec(case, a, b, s, label, fails)
        compare_eul(case, a, b, s, label, fails)
    shards = [f for f in os.listdir(os.path.join(b["dir"], "OUTPUT")) if re.search(r"\.rank\d+\.", f)
              and not re.match(r"^(step-log|pin-dump|ring)\.rank\d+\.txt$", f)]
    if shards:
        fails.append("%s: a rank's shard left in OUTPUT: %s" % (label, shards[:4]))
    sh = [int(x) for x in SHARED.findall(b["text"])]
    print("  %s shared keys per sweep: %s" % (label, sh))
    if len(sh) != case.sweeps or any(sh[K:]):
        fails.append("%s shared keys: %r per sweep, one line per sweep and 0 from sweep %d expected" %
                     (label, sh, K + 1))
    hl = WITNESS.findall(b["text"])
    S = segments_sum(b["dir"])
    if not hl:
        fails.append("%s witness: no hand-over line" % label)
    else:
        h, st_, ev, c = (int(x) for x in hl[-1])
        want = witness_count(hv, case.sweeps) if hv is not None else None
        how = "the paths give"
        if want is None and case.handed is not None and b["blocks"] == case.blocks:
            want, how = case.handed, "stated"
        most = MOST.findall(b["text"])
        mk = int(most[-1]) if most else None
        print("  %s witness: handed over %d (stages %d, events %d, sweeps %d), segments S = %d, %s %s; the most of one "
              "parcel %s, K = %d" % (label, h, st_, ev, c, S, how, want, mk, K))
        if mk != K:
            fails.append("%s witness: the most hand-overs of one parcel printed %s, K = %d" % (label, mk, K))
        if h != c or st_ or ev or c < S or (want is not None and c != want):
            fails.append("%s witness: handed over %d (stages %d, events %d, sweeps %d), S = %d" % (label, h, st_, ev,
                                                                                                  c, S))
    if case.need_segments and S <= 0:
        fails.append("%s witness: S = 0 (no trajectory zone with a segment)" % label)


def binary_legs(case, argv, fails):
    """The legs again with binary particle files (real64 columns): from sweep K + 1 on, each binary file is the 1-rank
    file byte for byte at 2 and 4 ranks."""
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    b = copy.copy(case)
    b.name = case.name + "-bin"
    b.replace = case.replace + (("[IGLOO-IO]\n", "[IGLOO-IO]\nparticle-format = binary\n"),)
    root = os.path.join(TESTS, "mpi", case.folder, "OUTPUT", b.name)
    n2 = len(set(case.owner.split(",")))
    for blocks, n, owner, K in ((case.blocks, n2, case.owner, case.K), (4, 4, "0,1,2,3", case.K4)):
        a1 = leg(b, mpiexec, flag, drv, "b%d-n1" % blocks, blocks, 1, None, root)
        ref_check(a1, fails, "B ")
        an = leg(b, mpiexec, flag, drv, "b%d-n%d" % (blocks, n), blocks, n, owner, root)
        if a1["rc"] != 0 or an["rc"] != 0:
            fails.append("B %d ranks: exit %s / %s" % (n, a1["rc"], an["rc"]))
            continue
        for s in range(K + 1, b.sweeps + 1):
            bad, _, sa = differing(a1, an, s)
            nbin = sum(1 for f in sa if f.endswith(".bin"))
            print("  B %d ranks sweep %d: %d binary particle files, %d differ" % (n, s, nbin, len(bad)))
            if bad or nbin < 4:
                fails.append("B %d ranks sweep %d: %d binary files, %r differ" % (n, s, nbin, bad[:4]))


def scatter_rows(path, xf):
    """{ID: [row text, ...]} of a text scatter file's rows with x < xf, in file order."""
    out, cols = {}, []
    for line in open(path):
        st = line.strip()
        if st.lower().startswith("variables"):
            cols = re.findall(r'"([^"]*)"', st)
            continue
        if not st or not (st[0].isdigit() or st[0] in "-+."):
            continue
        v = st.split()
        if float(v[0]) < xf:
            out.setdefault(int(float(v[cols.index("ID")])), []).append(st)
    return out


def scatter_ramp(case, argv, fails, xf, eps, M=2):
    """The scatter accumulator across a changing quantum: the deck's legs at 1 rank and at its owner map on
    `--gas-ramp M eps` and `fsample-traj = 5000`. A parcel's piece up to the rank face xf is the 1-rank computation on
    the same gas and quantum: in sweeps 1 to M + K each parcel's scatter rows before xf are the 1-rank run's, row for
    row; the quantum differs between those sweeps (non-vacuity)."""
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    c = copy.copy(case)
    c.name = case.name + "-scatter-ramp"
    c.sweeps = M + case.K + 1
    c.replace = case.replace + (("[IGLOO-IO]\n", "[IGLOO-IO]\nfsample-traj = 5000\n"),)
    root = os.path.join(TESTS, "mpi", case.folder, "OUTPUT", c.name)
    ramp_ = ("--gas-ramp", str(M), repr(eps))
    n2 = len(set(case.owner.split(",")))
    a = leg(c, mpiexec, flag, drv, "ramp-n1", case.blocks, 1, None, root, extra=ramp_)
    b = leg(c, mpiexec, flag, drv, "ramp-n%d" % n2, case.blocks, n2, case.owner, root, extra=ramp_)
    for lg in (a, b):
        if lg["rc"] != 0:
            fails.append("S %s: exit %s: %s" % (lg["tag"], lg["rc"], block_run.stop_line(lg["text"])))
            return
    q = quanta(a["text"])
    print("  S quantum per sweep at 1 rank: %s" % [(re.findall(r"dNscat=\s*(\S+)", x) or [x])[0] for x in q])
    if len(set(q[:M + case.K])) < M + case.K:
        fails.append("S: the quantum of sweeps 1-%d does not change (%r): the leg tests nothing" %
                     (M + case.K, q[:M + case.K]))
    for s in range(1, M + case.K + 1):
        f = sorted(n for n, (k, e) in streams(a["dir"], s).items() if k == "scatter" and e == "dat")
        if not f:
            fails.append("S sweep %d: no text scatter file" % s)
            continue
        ra = scatter_rows(os.path.join(a["dir"], "OUTPUT", f[0]), xf)
        rb = scatter_rows(os.path.join(b["dir"], "OUTPUT", f[0]), xf)
        n = sum(len(v) for v in ra.values())
        more = sum(max(0, len(rb.get(k, [])) - len(ra.get(k, []))) for k in set(ra) | set(rb))
        bad = sorted(k for k in set(ra) | set(rb) if ra.get(k) != rb.get(k))
        print("  S sweep %d: %d scatter rows before the face at 1 rank; %d parcels differ, %d rows more at %d ranks" %
              (s, n, len(bad), more, n2))
        if not n:
            fails.append("S sweep %d: no scatter row before the face (non-vacuity)" % s)
        if bad:
            fails.append("S sweep %d: the rows before the face of parcels %r differ from the 1-rank run's" %
                         (s, bad[:6]))


def pair_legs(case, argv, fails, label, formats=("text", "binary")):
    """The deck's 2-block legs (1 rank, its owner map), in text by compare and with binary particle files byte for
    byte, from sweep K + 1 on the 1-rank sweep's (formats: either or both); the failures prefixed with label."""
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    own = []
    n2 = len(set(case.owner.split(",")))
    for fmt in formats:
        cc = copy.copy(case)
        if fmt == "binary":
            cc.name = case.name + "-bin"
            cc.replace = case.replace + (("[IGLOO-IO]\n", "[IGLOO-IO]\nparticle-format = binary\n"),)
        root = os.path.join(TESTS, "mpi", case.folder, "OUTPUT", cc.name)
        a = leg(cc, mpiexec, flag, drv, "b%d-n1" % case.blocks, case.blocks, 1, None, root)
        ref_check(a, own, "B " if fmt == "binary" else "")
        b = leg(cc, mpiexec, flag, drv, "b%d-n%d" % (case.blocks, n2), case.blocks, n2, case.owner, root)
        if a["rc"] != 0 or b["rc"] != 0:
            own.append("%s exit %s / %s: %s" % (fmt, a["rc"], b["rc"], block_run.stop_line(b["text"])))
            continue
        if fmt == "text":
            compare(cc, a, b, case.K, own)
            continue
        for s in range(case.K + 1, case.sweeps + 1):
            bad, _, sa = differing(a, b, s)
            nbin = sum(1 for f in sa if f.endswith(".bin"))
            print("  %s B sweep %d: %d binary particle files, %d differ %s" % (label, s, nbin, len(bad), bad[:4]))
            if bad or not nbin:
                own.append("B sweep %d: %d binary files, %r differ" % (s, nbin, bad[:4]))
    fails.extend("%s: %s" % (label, f) for f in own)


def run_case(case, argv, extra_checks=None, pairs=("own", "twin")):
    """argv: <mpiexec> <numproc-flag> <blocksweep>. The legs of pairs (own: the deck's mesh at 1 rank and its owner
    map; twin: the 4-block twin at 1 and 4 ranks), the comparisons, extra_checks(legs, fails)."""
    mpiexec, flag, drv = argv[0], argv[1], os.path.abspath(argv[2])
    root = os.path.join(TESTS, "mpi", case.folder, "OUTPUT", case.name)
    os.makedirs(root, exist_ok=True)
    p = subprocess.run([sys.executable, "-B", os.path.join(TOOLS, "deposit_check.py"), "--selftest"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    fails = []
    if p.returncode != 0:
        fails.append("deposit_check.py --selftest: %s" % p.stdout.decode().strip().splitlines()[-1:])
    legs = {}
    sel = ((("b%d-n1" % case.blocks, case.blocks, 1, None),
            ("b%d-n%d" % (case.blocks, len(set(case.owner.split(",")))), case.blocks, len(set(case.owner.split(","))),
             case.owner)) if "own" in pairs else ()) + \
        ((("b4-n1", 4, 1, None), ("b4-n4", 4, 4, "0,1,2,3")) if "twin" in pairs else ())
    for tag, blocks, n, owner in sel:
        legs[tag] = leg(case, mpiexec, flag, drv, tag, blocks, n, owner, root)
        lg = legs[tag]
        ref_check(lg, fails)
        print("  leg %s: exit %s, witness %s" % (tag, lg["rc"], block_run.witness(lg["text"], n)))
        if lg["rc"] != 0 or not block_run.witness(lg["text"], n):
            fails.append("leg %s: exit %s, witness %s: %s" % (tag, lg["rc"], block_run.witness(lg["text"], n),
                                                             block_run.stop_line(lg["text"])))
        if owner is None and WITNESS.search(lg["text"]):
            fails.append("leg %s: a 1-rank run printed a hand-over line" % tag)
    if not any(f.startswith("leg ") for f in fails):
        nb = "b%d-n%d" % (case.blocks, len(set(case.owner.split(","))))
        if "own" in pairs:
            compare(case, legs["b%d-n1" % case.blocks], legs[nb], case.K, fails)
        if "twin" in pairs:
            compare(case, legs["b4-n1"], legs["b4-n4"], case.K4, fails)
    if extra_checks:
        extra_checks(legs, fails)
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] %s: every sweep from K + 1 on is the 1-rank sweep (%s)" %
          (case.name, "2 and 4 ranks" if tuple(pairs) == ("own", "twin") else " and ".join(pairs)))


def selftest():
    """The hand-over rule on hand-made one-rank paths (2 blocks, the rank face at x = 0.075 m): a path along +x counts
    one hand-over, a path that crosses the face again after a 201 wrap three (the wrap from rank 1's block to rank
    0's is one); rows not per cell crossing, a path that crosses the face back, a first row on the face and a last
    one 0.4 um from it are refused."""
    import tempfile
    cases = (("one way", True, [0.01, 0.05, 0.075, 0.1], "h = [1]"),
             ("again after a wrap", True, [0.01, 0.075, 0.12, 0.15, 0.0, 0.05, 0.075, 0.1], "h = [3]"),
             ("rows by distance", False, [0.01, 0.05, 0.075, 0.1], "needs a row per cell crossing"),
             ("back and forth", True, [0.01, 0.08, 0.07, 0.1], "crosses the rank face"),
             ("start on the face", True, [0.075, 0.1], "starts on the rank face"),
             ("end on the face, printed rounded", True, [0.01, 0.05, 0.0750004], "ends on the rank face"))
    fails = []
    for name, dcell, xs, want in cases:
        d = tempfile.mkdtemp(prefix="steady-rank-selftest-")
        try:
            os.makedirs(os.path.join(d, "OUTPUT"))
            open(os.path.join(d, "input.ini"), "w").write("[IGLOO-IO]\n" + ("print-dcell = 1\n" if dcell else
                                                                            "print-ds = 0.002\n"))
            rows = "".join("%r 0.025 0.025 1\n" % x for x in xs)
            open(os.path.join(d, "OUTPUT", "trajectories-A.dat"), "w").write(
                'variables = "X" "Y" "Z" "ID"\nZONE T="Mat A Group  1 ID 1 parent 0", I=%d\n%s' % (len(xs), rows))
            c = Case("selftest", "standard/drag-stokes", 2, "0,1", 1, sweeps=1, K=1, K4=1)
            try:
                hv = handovers(c, dict(dir=d), 2, "0,1")
                got = "h = %s" % sorted(v[0] for v in hv.values())
                ok = got == want
            except SystemExit as e:
                got = str(e)
                ok = not want.startswith("h = ") and want in got
        finally:
            shutil.rmtree(d, ignore_errors=True)
        print("  %s: %s" % (name, got))
        if not ok:
            fails.append("%s: %s, expected %s" % (name, got, want))
    fails.extend(selftest_ref())
    for f in fails:
        print("[FAIL] " + f)
    if fails:
        sys.exit(1)
    print("[PASS] steady_rank.py: one hand-over on a path along +x, three across a wrap; rows by distance, a path "
          "back across the face, a start and an end on the face refused; a 1-rank leg's repeat copied, a sweep that "
          "differs refused")


def selftest_ref():
    """ref_extend on hand-made 2-sweep outputs: equal sweeps copied to sweeps 3 and 4 (files, the deposits dump with
    its SWEEP line, the quantum lines); a particle file, the deposits dump or a quantum line that differs listed, and a
    file sweep 1 wrote and sweep 2 did not."""
    import tempfile
    fails = []
    q = " >> scatter cloud [A] q\n"
    tr = "trajectories-A-sweep1.dat"
    dp = "deposits-2.txt"
    for name, alter, want in (("equal", None, []), ("a file", tr, [tr]), ("the dump", dp, [dp]),
                              ("a quantum", "text", ["the scatter quantum lines"]),
                              ("a missing file", "gone", ["exits-A.dat (sweep 2 wrote none)"])):
        d = tempfile.mkdtemp(prefix="steady-rank-selftest-")
        try:
            out = os.path.join(d, "OUTPUT")
            os.makedirs(out)
            for s in (1, 2):
                for f in ("trajectories-A%s.dat" % sweep_tag(s), "source%s.tec" % sweep_tag(s)):
                    open(os.path.join(out, f), "w").write("rows\n" + ("x\n" if f == alter else ""))
                open(os.path.join(out, "deposits-%d.txt" % s), "w").write(
                    "SWEEP %d\ncells\n" % s + ("x\n" if "deposits-%d.txt" % s == alter else ""))
            if alter == "gone":
                open(os.path.join(out, "exits-A.dat"), "w").write("rows\n")
            text = q + (q.replace(" q", " r") if alter == "text" else q)
            n, bad = ref_extend(d, text, 2, 4)
            got = sorted(os.listdir(out))
            print("  ref_extend, %s: %d compared, %s differ" % (name, n, bad))
            if bad != want or n != 4 + len(want) * (alter == "gone"):
                fails.append("ref_extend, %s: %d compared, %r differ, %r expected" % (name, n, bad, want))
            if not want:
                for f in ("trajectories-A-sweep3.dat", "source-sweep2.tec", "deposits-4.txt"):
                    if f not in got:
                        fails.append("ref_extend, equal: %s not written (%s)" % (f, got))
                d4 = open(os.path.join(out, "deposits-4.txt")).read()
                if d4 != "SWEEP 4\ncells\n":
                    fails.append("ref_extend, equal: deposits-4.txt %r" % d4)
        finally:
            shutil.rmtree(d, ignore_errors=True)
    return fails


if __name__ == "__main__" and sys.argv[1:] == ["--selftest"]:
    selftest()

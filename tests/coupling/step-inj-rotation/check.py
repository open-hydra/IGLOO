#!/usr/bin/env python3
"""step-inj-rotation: a site of several pinned points releases at them in rotation; the points are the steady ones.

Deck J (tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1) with [IGLOO-BC] ds = 1.0 (cm): pin_particles_bc_ds
puts several points in each 25 x 25 mm face cell. N = 3, dt = 1e-4, 400 steps (step-inj-train B's timeline).
  P1 every site holds P >= 2 points; some site releases more than P times
  P2 the k-th release of a site (k from 0) is at its point 1 + mod(k, P), bit for bit (release record, POINT lines)
  P3 the release times and masses are step-inj-train B's (the rate of a site does not depend on its points)
  P4 the same deck run steady (time-accurate = false, IGLOO_EXE): its injection record's rows in ID order (the
     pinning order) are the sites' points, each site's in its own order (1e-12 m)
Usage: check.py <stepdrive>"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import inj_tools as it  # noqa: E402

fails = []
drv = os.path.abspath(sys.argv[1])
OUT = os.path.join(HERE, "OUTPUT")
deck = it.make_deck(os.path.join(OUT, "deck-j"), ["--nx", 4, "--ny", 2, "--nz", 2, "--kv", 1, "--kt", 1])
dd = it.write_case(os.path.join(OUT, "ta"), deck, "rotation", bc="parcels-per-cell = 3\nds = 1.0")
rc, out, err, log = it.leg(drv, dd, ["run", 3, 1e-4, 400, "OUTPUT/end.bin"], "ta", threads=1, fails=fails)


def near(u, v):
    return max(abs(a - b) for a, b in zip(u, v)) <= 1e-12


if rc == 0:
    d = it.parse(log)
    got = it.rows(os.path.join(dd, "OUTPUT", "injection-A.bin"))
    sites = d["SITE"]
    P = [s["P"] for s in sites]
    print("  %d sites, points per site %s, %d releases" % (len(sites), P, len(got)))
    if len(sites) != 4 or min(P) < 2:
        fails.append("P1: sites %d, points per site %s (expected 4 sites of 2 points or more)" % (len(sites), P))
    order = it.site_order(2, 2)
    want, _ = it.release_train(4, order, 3, [1e-4] * 400, it.rate_401(2, 2))
    if len(got) != len(want) or any(it.rel(r["time"], w["t"]) > 1e-12 or it.rel(r["M"], w["M"]) > 1e-12
                                    for r, w in zip(got, want)):
        fails.append("P3: %d releases, expected %d with step-inj-train B's times and masses" % (len(got), len(want)))
    else:
        k = [0] * len(sites)
        wrapped = False
        for r, w in zip(got, want):
            s = w["site"]
            pts = d["POINT"].get((1, 1, s + 1))
            if not pts:
                fails.append("P2: no POINT line of site %d" % (s + 1))
                break
            if [r["X"], r["Y"], r["Z"]] != pts[k[s] % len(pts)]:
                fails.append("P2: site %d release %d at %r, its point %d is %r" %
                             (s + 1, k[s], [r["X"], r["Y"], r["Z"]], k[s] % len(pts) + 1, pts[k[s] % len(pts)]))
                break
            k[s] += 1
            wrapped = wrapped or k[s] > len(pts)
        if not wrapped:
            fails.append("P1: no site released more than its %s points" % P)
    sd = it.write_case(os.path.join(OUT, "steady"), deck, "rotation, steady twin", bc="ds = 1.0", ta="false")
    p = subprocess.run([os.environ["IGLOO_EXE"]], cwd=sd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    open(os.path.join(sd, "OUTPUT", "steady.out"), "wb").write(p.stdout)
    ref = [[r["X"], r["Y"], r["Z"]] for r in sorted(it.rows(os.path.join(sd, "OUTPUT", "injection-A.bin")),
                                                     key=lambda r: r["ID"])]
    owner = []
    for x in ref:
        hits = [key for key, pts in d["POINT"].items() for q in pts if near(x, q)]
        owner.append(hits[0] if len(hits) == 1 else None)
    ok = p.returncode == 0 and len(ref) == sum(len(v) for v in d["POINT"].values()) and None not in owner
    for key, pts in d["POINT"].items():
        seq = [x for x, o in zip(ref, owner) if o == key]
        ok = ok and len(seq) == len(pts) and all(near(u, v) for u, v in zip(seq, pts))
    if not ok:
        fails.append("P4: steady rc %d, %d steady points (%d without a site), against the sites' %d points in order" %
                     (p.returncode, len(ref), owner.count(None), sum(len(v) for v in d["POINT"].values())))

it.finish(fails, "step-inj-rotation", "the releases of a site cycle over its pinned points, the steady run's")

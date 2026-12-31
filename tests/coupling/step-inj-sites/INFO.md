# step-inj-sites

The injection sites of a time-accurate run with `[IGLOO-BC] parcels-per-cell` N > 0: at set-up the steady pinning
(`pin_particles`, `dropZeroFlow`) runs as in a steady run and its points become the sites, one per (boundary face
cell, group), in pinning order; the population starts empty. The deck is built at test time
(`tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1`, four 401 cells on face 1); `stepdrive run` writes the
SITE and POINT lines at START (`tools/inj_tools.parse`).

| Leg | Input | Expected |
|---|---|---|
| S1 | N = 3 | notice `4 sites, 4 points, parcels-per-cell = 3` once; keys (1, 1, m, n) m outer; one point (1e-8, (m - 1/2) dy, (n - 1/2) dz) each, 1e-12 m; site state zero |
| S2 | `fsample = 2` | sites (1, 1, 1, 2), (1, 1, 2, 2) |
| S3 | field 1 = 0 in cell (2, 1) | dropZeroFlow's notice; 3 sites |
| S4 | `--families 2` | 8 sites, 4 per group |
| S5 | N = 0 | no notice, no pinning, no SITE line, offers huge, no release record, population version 4 with the sections word 4 (no injection section) |
| S6 | `ds = 1.0`, `out-injection = on` | the time-accurate notice of keys without effect lists both at N = 0 only |
| S7 | steady run, N = 3 | `[IGLOO-BC] parcels-per-cell is read by a time-accurate run only: ignored` once |
| S8 | a planar slab, `--nx 4 --ny 2 --nz 1` | 2 sites (1, 1, m, 1), points (1e-8, (m - 1/2) dy, 0.025) |

RED: on a build without the key every leg stops on `IGLOO: unknown key in a section of input.ini`. A pinning without
`dropZeroFlow` fails S3 (4 sites); sites keyed by injection cell alone fail S4 (4 sites); a time-accurate set-up that
pins at N = 0 fails S5 ('Placing particles').

Not seen here: the points of `ds`-based pinning (step-inj-rotation), the rate and the releases (step-inj-train).

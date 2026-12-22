# step-inj-v3

The version-3 population file (birth records, injection sites, released totals) against decks with other sites, and
the older versions read by an injecting run. Decks built at test time from `tools/make_box_case.py --nx 4 --ny 2 --nz
2 --kv 1 --kt 1`, inlet cells rewritten 400 for the variants; NoDrag, NoHeat, dt = 1e-4. A refusal is
`read_population`'s: stepdrive exits 1 after ` [FAIL] <why>`.

| Leg | Expected |
|---|---|
| V1 | a 4-site file read by a 3-site deck: `material A group 1 holds 4 injection sites, the run 3` |
| V2 | sites (1,1), (2,1) read by sites (1,1), (2,2): `2 injection sites in the file and 2 in the run: site 2 is face cell (1,1,2,1) in the file, (1,1,2,2) in the run` |
| V3 | read by N = 0: `holds 4 injection sites, the run 0` |
| V4 | a version-1 file (N = 0, 50 steps, 5e-3 s) read by N = 3: first release at 6e-3 s, M = 10 dt rate; totals zero |
| V5 | 8 bytes appended: `holds bytes past its injection sites` |
| V6 | the set-up load (`[IGLOO-Parameters] population`): the file's totals at START, and each site's pending mass, last release (4e-3 s) and count (4) exactly |

Version 1 and 2 files without injection keep their gates (`step-restart`, `step-wall-restart`).

RED: on a build that writes the population file as version 1 (no injection section): V1-V3, V5 run instead of
refusing, V6's totals are zero. A set-up load that
restores the totals but starts the sites at the file's time fails V6's site lines (0 releases). V4 is a guard of the
version-1 path (GREEN on that build): a reader that starts the sites at 0 s releases at step 2 (5.1e-3 s, M = dt rate).

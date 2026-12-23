# step-inj-v3

The version-3 population file (birth records, injection sites, released totals) against decks with other sites and
with values out of range, and the older versions read by an injecting run. Decks built at test time from
`tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1`, inlet cells rewritten 400 for the variants; NoDrag,
NoHeat, dt = 1e-4. A refusal is `read_population`'s: stepdrive exits 1 after ` [FAIL] <why>`, before any step (no
START or STEP line, no output file). The patched files are V1's `v3.bin` with one value replaced at its offset
(`tools/step_tools.decode_pop`) and decoded again before use.

| Leg | Expected |
|---|---|
| V1 | a 4-site file read by a 3-site deck: `material A group 1 holds 4 injection sites, the run 3` |
| V2 | sites (1,1), (2,1) read by sites (1,1), (2,2): `2 injection sites in the file and 2 in the run: site 2 is face cell (1,1,2,1) in the file, (1,1,2,2) in the run` |
| V3 | read by N = 0: `holds 4 injection sites, the run 0` |
| V4 | a version-1 file (N = 0, 50 steps, 5e-3 s) read by N = 3: first release at 6e-3 s, M = 10 dt rate; totals zero |
| V5 | 8 bytes appended: `holds bytes past its injection sites` |
| V6 | the set-up load (`[IGLOO-Parameters] population`): the file's totals at START, and each site's pending mass, last release (4e-3 s) and count (4) exactly |
| V7 | site 1's release count -1: `material A group 1, injection site 1 (face cell (1,1,1,1)) has a negative release count: -1` |
| V8 | site 1's pending mass NaN, -1 and +inf: `... has a pending mass that is not finite and >= 0: NaN kg` (`-1.000000E+00 kg`) |
| V9 | site 1's last release NaN: `... has a last release time that is not finite: NaN s` |
| V10 | the released mass NaN, the momentum's z +inf: `material A has a released total that is not finite: mass NaN kg, momentum (...) kg m/s, energy ... J` |
| V11 | `stepdrive readstate` after a refused read (v3.bin by deck J3; site 4's pending mass NaN, the section's last check; v3.bin with 8 bytes appended, refused after the section): INJ 0 zero, every site at its reset (pending 0, last release the file's time, 0 releases), exactly; v3.bin holds a mass > 0 and 4 releases a site |

Version 1 and 2 files without injection keep their gates (`step-restart`, `step-wall-restart`).

Every read resets the sites and totals before the slots (nothing pending, nothing released, the last release at the
file's time); a version-3 file sets them only when read whole, so V11's state after a refusal is that reset.

RED: on a build that writes the population file as version 1 (no injection section): V1-V3, V5 run instead of
refusing, V6's totals are zero. A set-up load that
restores the totals but starts the sites at the file's time fails V6's site lines (0 releases). V4 is a guard of the
version-1 path (GREEN on that build): a reader that starts the sites at 0 s releases at step 2 (5.1e-3 s, M = dt rate).
A reader without the value checks runs V7-V10 (exit 0, a step taken): a count of -1 takes point 1 + mod(-1, P), 0 on
a site of several points (a position read outside its points); a NaN pending mass or last release silences the site
for good, a NaN total reaches `injected_totals`. A reader that sets the totals as it reads them fails V11's three legs
(the file's mass after the refusal), one that sets the sites at the end of the section its trailing-bytes leg, one
that sets each site once checked its last-check and trailing-bytes legs; without the finite tests the +inf legs run.

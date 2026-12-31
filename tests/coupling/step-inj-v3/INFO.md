# step-inj-v3

The population file of a run with sites (version 4: 64-bit IDs, birth records, injection sites with each group's ID
base, released totals) against decks with other sites and with values out of range, IGLOO 2.2.0's version 3 (no ID
base) and the older versions read by an injecting run. Decks built at test time from
`tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1`, inlet cells rewritten 400 for the variants; NoDrag,
NoHeat, dt = 1e-4. A refusal is `read_population`'s: stepdrive exits 1 after ` [FAIL] <why>`, before any step (no
START or STEP line, no output file). The patched files are V1's `v3.bin` with values replaced at their offsets
(`tools/step_tools.decode_pop`) and decoded again before use.

| Leg | Expected |
|---|---|
| V1 | a 4-site file read by a 3-site deck: `material A group 1 holds 4 injection sites, the run 3` |
| V2 | sites (1,1), (2,1) read by sites (1,1), (2,2): `2 injection sites in the file and 2 in the run: site 2 is face cell (1,1,2,1) in the file, (1,1,2,2) in the run` |
| V3 | read by N = 0: `holds 4 injection sites, the run 0` |
| V4 | a version-1 file (N = 0, 50 steps, 5e-3 s; written as version 4, rewritten by `step_tools.to_version1`) read by N = 3: first release at 6e-3 s, M = 10 dt rate; totals zero |
| V5 | v3.bin without its record section (`step_tools.without_records`), 8 bytes appended: `holds bytes past its injection sites` |
| V6 | the set-up load (`[IGLOO-Parameters] population`): the file's totals at START, and each site's pending mass, last release (4e-3 s) and count (4) exactly |
| V7 | site 1's release count -1: `material A group 1, injection site 1 (face cell (1,1,1,1)) has a negative release count: -1` |
| V8 | site 1's pending mass NaN, -1 and +inf: `... has a pending mass that is not finite and >= 0: NaN kg` (`-1.000000E+00 kg`) |
| V9 | site 1's last release NaN: `... has a last release time that is not finite: NaN s` |
| V10 | the released mass NaN, the momentum's z +inf: `material A has a released total that is not finite: mass NaN kg, momentum (...) kg m/s, energy ... J` |
| V11 | `stepdrive readstate` after a refused read (v3.bin by deck J3; site 4's pending mass NaN, the last value check; V5's file, refused after the section): INJ 0 zero, every site at its reset (pending 0, last release the file's time, 0 releases), exactly; v3.bin holds a mass > 0 and 4 releases a site |
| V12 | V1's file rewritten as version 3 with its lastID 1000 (`tools/step_tools.to_version3`), read by deck J, 50 steps: the ID base is the file's lastID and the counts its sites' (4 each): the first four releases at 5e-3 s are IDs 1017-1020 |
| V13 | group 1's ID base -1 (every site's count raised to 100, so that no later check refuses the file): `material A group 1 has a negative ID base: -1`; its base 17, above its lastID 16: `... has the ID base 17, above its largest ID given, 16`; site 1's count 3 with parcel 13 (0 + 1 + 4 × 3) in flight: `...: parcel 13 holds an ID that injection site 1 gives again from its release count 3 (ID base 0)` |
| V14 | `stepdrive readstate`, its `BASE` line: the base 5 from a file read whole; 16, the group's last ID given as the refused read leaves it, from the same file with site 4's count 1, refused by the section's last check (parcel 13 = 5 + 4 + 4 × 1) |
| V15 | group 1's last ID given 15 with parcel 16 in flight (every other check passes): `parcel 16 of A holds an ID above its group's largest ID given, 15`, no step |
| V16 | `stepdrive readstate v3.bin <cut>`, its `BASE` and `LIVE` lines: v3.bin read whole, then the same file with group 1's last ID given 8, cut after its slot 4, refused (`ends before its last slot`): BASE 8, LIVE 4 4 (slots 1-4 in flight, the largest ID 4, not above the base) |
| V17 | v1.bin (version 1, no parcel) with group 1's last ID given -5: refused, `material A group 1 has a negative largest ID given: -5`, no step |
| V18 | v3.bin with its sections word 13 (bit 8 beside the sites' 1 and the records' 4): refused, `holds the sections word 13: bits other than 1 (sites), 2 (wall window) and 4 (records) are unknown`, no step |
| V19 | v3.bin with site 1's release count 2147483647 (the largest default integer, the population file's 32 bits; its next ID 8589934589 fits int64), 50 steps of deck J: the run stops, `material A group 1, injection site 1 has released 2147483647 parcels, the most its release count holds` |
| V20 | k1.bin (2 sites) with group 1's last ID given and ID base 2^63 - 2 and both release counts 0, 50 steps of deck K1: site 1 may release 2^63 - 1, site 2's ID would pass it, so the run stops with the 64-bit limit's text and every release ID is in (2^63 - 2, 2^63 - 1] |
| V21 | two groups (one material, `--families 2`, 4 sites a group): 50 steps write f2.bin (last IDs 16, bases 0); group 2's ID base set to its last ID 16; 50 more steps from it: the release record's (group, ID) pairs are each group's own base + s + 4 k over its sites' counts before and after (group 1 from 17, group 2 from 33), each group releasing |

Version 1 and 2 files without injection keep their gates (`step-restart`, `step-wall-restart`).

Every read resets the sites and totals before the slots (nothing pending, nothing released, the last release at the
file's time); a file with sites (version 3 or 4) sets them, and every binary file its groups' ID bases, only when read
whole, so V11's state after a refusal is that reset; after a refused read each group's ID base is its last ID given
as the read leaves it, V14's 16.

RED: on IGLOO 2.2.0 (the files with sites are version 3) V1 fails on the version and V12-V16 do not run; a version-3
reader that takes the ID base 0 releases V12's IDs 17-20, one that starts the counts at 0 IDs 1001-1004. A reader
that leaves a version-4 file's sites and totals at the reset (sets them for version 3 only) fails V6: the SITE lines
at START (0, 5e-3 s, 0) against the file's (3.863636e-06 kg, 4e-3 s, 4), INJ zero. A run that does not set each
group's base to its last ID after a refused read fails V14's refused leg: BASE 0 (the bases it had) or 5 (the file's,
set as it is read). A reader without the slots' last-ID check reads V15's file whole (exit 0, a step taken). A reader
that does not free a group's slots when it reads the group's header leaves the first file's parcels in the slots a
refused read does not reach: V16's LIVE 16 16, above the base 8. A reader
without the base checks runs V13's legs (exit 0, a step taken):
the next release of site 1 then takes ID 13, the ID of a parcel in flight, on the third leg. On a build that writes
the population file as version 1 (no injection section): V1-V3, V5 run instead of
refusing, V6's totals are zero. A set-up load that
restores the totals but starts the sites at the file's time fails V6's site lines (0 releases). V4 is a guard of the
version-1 path (GREEN on that build): a reader that starts the sites at 0 s releases at step 2 (5.1e-3 s, M = dt rate).
A reader without the value checks runs V7-V10 (exit 0, a step taken): a count of -1 takes point 1 + mod(-1, P), 0 on
a site of several points (a position read outside its points); a NaN pending mass or last release silences the site
for good, a NaN total reaches `injected_totals`. A reader that sets the totals as it reads them fails V11's three legs
(the file's mass after the refusal), one that sets the sites at the end of the section its trailing-bytes leg, one
that sets each site once checked its last-check and trailing-bytes legs; without the finite tests the +inf legs run.
A reader without the negative-last-ID refusal reads V17's file (exit 0, `x.bin` written), one without the sections
word's check V18's. Without the count's stop V19's run goes on (exit 0). Without the first clause of the 64-bit stop
V20 releases the ID -9223372036854775808 before the second clause stops the run. A run that numbers each group's
releases from the other group's base, where it offers them and where it commits them, fails V21: group 1's releases
take IDs 33, 34, ... in place of 17, 18, ...; numbered so where they are offered only, the run stops at the commit's
own check (`a release ID off the cell rule`).

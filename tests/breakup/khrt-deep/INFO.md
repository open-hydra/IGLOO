# INFO — breakup/khrt-deep (breakup children to the fourth generation)

## What this is
An end-to-end case on which KH-RT breakup children shed children of their own, down to the fourth generation, whose
parcels shed nothing. It gates the child-ID rule over every generation, the cap on the depth, the IDs above
99 999 999 in every particle file, and `probe-ids` on 64-bit IDs. `mpi-khrt-deep` runs the same deck on one rank and
on four.

## Case construction
`check.py` builds the deck at test time in `OUTPUT/serial/` (or `OUTPUT/mpi/`): `tools/make_box_case.py --nx 30
--ny 5 --nz 5 --ug 150 --kv 0.05 --rp-sweep`, a 0.15 × 0.05 × 0.05 m box with 25 inlet cells, one pinned parcel each
(`ds = 10`). The radii: 18 from 10 to 30 µm, which break up, and 7 of 0.2 µm, which do not. Water, with the phase and
property files of `khrt-e2e`. `Reitz-KHRT` with B0 = 0.08, B1 = 5, WeLimit = 0.1 and mShedLim = 0.3, so that a
child's own Weber number still exceeds the limit. Further settings: `plane-x = 0.1`, `print-dcell = 10`,
`time-end = 1e-3` s (the snapshot), `out-file = S`, one thread.

A child's ID is `childID(n0, P, o) = B(g+1) + (P − B(g) − 1)·1000 + o`, with B(0) = 0 and
B(g+1) = B(g) + n0·1000^g, for the o-th child of a parent P of generation g. With n0 = 25 the fourth generation's IDs
reach 25 025 025 025 025: past the 8 characters of the narrow ID column, and past 2^31.

## What `check.py` gates
- **K1** The breakup passes print children at Loop 1 to 4 and none at a fifth.
- **K2** The exit record by generation: generations 0 to 4 present, none deeper (the fourth sheds nothing).
- **K3** Every child's ID is `childID(25, parent, ordinal)` (`tools/child_ids.check_zones` on the trajectory
  zones), with children of parents other than 1 present.
- **K4** Each particle file (exits, planes, trajectory zones, snapshot, scatter) holds an ID above 99 999 999, and no
  ID column is in asterisks. The release record holds the 25 pinned parcels; it carries no child.
- **K5** (`mpi-khrt-deep`) The 4-rank run reports its rank count. Its particle files are the one-rank run's, byte for
  byte, and its coupling source agrees within `tools/compare_tec.py`'s scale-relative tolerance.
- **K6** (serial) `probe-ids` lists a generation-3 parcel above 2^31, its ancestors and the range of its children's
  IDs (a token longer than 24 characters). Those parcels alone are integrated, and each trajectory zone is the full run's.
- **K7** (serial) `probe-ids = 0-9223372036854775807` is refused with "probe-ids: more than 2147483647 IDs".
- **K8** (serial) The depth cap where it acts. On the deck above the fourth generation sheds nothing by its physics,
  so the cap is pinned on a second deck: the same box with B1 = 1, where a fourth-generation parcel sheds when the
  cap is off, and planes at x = 8.2 µm to 0.1 m, the first ones just past that parcel's birth. `probe-ids` lists the
  first-child chain of pinned parcel 4 down to generation 4 (`4 3026 3025026 3025025026 3025025025026`). The deck
  that ran has B1 = 1 and those planes. Passes 1 to 4 print children, no fifth pass does, the exit record holds the
  five parcels of the chain, and each is inside at the end time (in the snapshot, exit code 0). Under the cap the
  stripping still thins the fourth-generation parcel's drops and the stripped mass stays on it: its `mdot` is the
  same at every plane it crosses and in its exit record (within the prints, `ES16.8E2` and `E13.6E2`), one crossing
  coming before its drop has lost `mShedLim` of its birth mass, so before any shed could fire (a shed needs
  m < (1 − mShedLim)·m₀, m₀ the drop mass at birth); and its drop mass at the end time is below (1 − mShedLim) of its
  birth value: the shed's mass condition was met, and the cap had a shed to stop.

## Measured
Children per pass: 178, 404, 338 and 80. Exits per generation: 25, 178, 404, 338 and 80. 992 children have parents
other than 1, and 0 are off the rule. Rows with an ID above 99 999 999: 407 in the trajectory zones, the exits, the
planes and the snapshot each, and 150 in the scatter cloud. The largest exit ID is 17 030 025 025 026.

K6 lists `4 3026 3025026 3025025026 3025025025026-3025025026025`. It integrates 5 parcels, the four ancestors and the
one child, each zone the full run's.

K8: children per pass 19, 9, 6 and 3; the five parcels inside at the end time, the nearest 0.35 mm from the outlet.
The fourth-generation parcel crosses the 10 planes, 3 of them before it has lost `mShedLim` of its birth drop mass;
its `mdot` is 1.13809096·10⁻⁴ kg/s at every crossing and 1.138090·10⁻⁴ in its exit record; its drop mass ends at
0.3041 of its birth value 9.799530·10⁻¹⁶ kg. On 4 ranks the 6 particle files are the one-rank run's, and the coupling source
is too (0 of 7100 values differ).

## Falsification
- The ID columns of a shedding material at 8 characters (10 for the plane file's): K4 (and `test_id_rows`'s wide
  rows) fail, the IDs in asterisks.
- The cap one generation early: K1 and K2 (no fourth pass, no fourth generation), K6 (no generation-3 parcel above
  2^31 with children) and K8 fail (children per pass 19, 9, 6; no fourth-generation parcel in the exit record, the
  snapshot or the planes).
- The cap never applied: K8 fails, with a fifth pass (children per pass 19, 9, 6, 3, 2), and the fourth-generation
  parcel's flow, 1.13809096·10⁻⁴ kg/s before its first shed, 3.90942934·10⁻⁵ after its second.
- The stripped mass removed from a parcel under the cap (the shed condition ignoring a pending child, the push still
  refused): K8 fails on the fourth-generation parcel's flow alone (1.13809096·10⁻⁴ kg/s at the planes
  before mShedLim, 3.90942934·10⁻⁵ after and in its exit record); every other test of the serial suite passes.
- The second deck's `B1` left at 5: K8 fails on the deck that ran.
- A child of a child given its rule's ID plus 1: K3 fails (822 children off the rule), and K8, whose chain then
  names IDs the run does not make.
- The probe list held in 32-bit integers: K6 integrates 3 of the 5 parcels, K8 3 of 5.
- `probe-ids` tokens of 24 characters: K6's range is cut and refused (`bad token "3025025025026-3025025026"`).
- The refusal of more than 2147483647 IDs with another message: K7 fails (exit 1, the message not found). Without
  the refusal the run dies on a segmentation fault.

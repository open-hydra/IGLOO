# step-inj-ownborn

Own-born parcels of a site are the live parcels of its group whose birth record (`iInj`, `fInj`) is the site's
face cell and whose cell is still the injection cell; a site releases only while it holds at most N of them. A
parcel of the population file (birth record 0) inside the injection cell does not count. Deck built at test time:
`tools/make_box_case.py --nx 4 --ny 2 --nz 2 --ug 0 --kv 1 --kt 1`, face-1 cell (1, 1) rewritten 402 (gp 0.5
kg/s/m^2, 10 m/s along the inward normal, 600 K; `tools/inj_tools.to402`), the other inlet cells 400; gas at rest; one
population parcel at rest in the injection cell; N = 1, dt = 1e-4, 600 steps.

| Check | Drag | Expected |
|---|---|---|
| H1 | NoDrag | a release every 19 steps from step 20, 31 releases, IDs 2-32, M = 19 dt x 3.125e-4 kg/s = 5.9375e-07 kg, velocity (10, 0, 0) (`tools/inj_tools.release_train` with the population parcel not counted) |
| H2 | NoDrag | the population parcel at rest at its point |
| H3 | Stokes, 3 stages | each released parcel stops at 1e-8 + 10 tau_p = 1.287e-2 m, inside the 0.0375 m cell: IDs 2 and 3 at steps 20 and 39, then no release (2 own-born parcels > N); the pending mass at the end 562 dt gp area = 1.75625e-05 kg |
| H4 | NoDrag | H1's deck run 1 step to `seed.bin` (version 4), its group's `lastID` and ID base set to 2^63 - 2 in the file, then 60 steps from it: the release takes ID 2^63 - 1 (base + 1 + 1 x 0), the largest 64-bit integer, and the next offer that would number one stops the run: `IGLOO: time-accurate injection: material A group 1 has released parcel IDs up to the largest one, 9223372036854775807 (parcel IDs are 64-bit integers)` |

A parcel at rest stays live: the time-accurate step ends a parcel only at a crossing it leaves through or when no
cell holds it (`eventsParcel`), never for its speed, so H3's two parcels stay in the cell to the end, as H2's does.

RED: counting every live parcel of the injection cell holds a site back until its own parcel leaves: H1 every 38
steps, 16 releases; H3 one release (the same oracle with the population parcel counted). The count test deleted, or
an own-born count of 0 (birth records not set or not read), gives H3 31 releases; a count test of `> N + 1` gives
H3 3 releases (IDs 2-4). Without the IDs' limit (or with the limit one ID late) H4's IDs wrap past 2^63 - 1 to
negative IDs and the run ends with exit code 0.

Not seen: a population parcel of a file with sites with a birth record (step-inj-restart carries birth records,
its leg S the count across a read).

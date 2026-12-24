# step-inj-restart

Restart identity with injection: N steps, the population file written (version 4: the birth records, the site
state, the released totals), read back by `read_population` and N more steps = 2N steps in one go, byte for byte on
the population file, the exit record and the release record. Deck J of step-inj-train, NoDrag, NoHeat, N = 3,
dt = 1e-4, 200 + 200 steps (releases in both halves, exits from step 160), one thread.

| Check | Expected |
|---|---|
| R1 | `full.bin` = `cont.bin`; `outloc-A.bin`, `injection-A.bin` of the continuation = the one-go run's |
| R2 | version 4; per site 39 releases, last at 0.039 s, pending 10 dt rate = 3.863636363636e-06 kg; released 6.027272727273e-04 kg; birth records of the live slots on face 1 |
| W | R1 with the outlet coded 301 and `[IGLOO-Erosion] model = none`: version 4 carries the wall window after the injection section |
| S | step-inj-ownborn H3's deck (the count binds), 80 steps against 30 + 50: the population file and the release record byte for byte, releases IDs 2 and 3 at steps 20 and 39 |
| O | R at gas order 2: R1 and R2 (the dual cells are located again at each offer, not stored in the file) |
| M | R on step-inj-train M2's two materials: R1 on the population file and both materials' exit and release records; R2 per material; `full.bin`'s injection section in material order, each material's released mass, momentum and energy = its `injected_totals` at the end of the one-go run (stepdrive's INJM lines, 1e-15): A 8.118367346939e-04 kg, B 4.059183673469e-04 kg |

RED: on a build that writes the population file as version 1 (no site state): the continuation starts its sites with
nothing pending and the
last release at the file's time, so its first release comes one cadence late (2.1e-2 s against 2.0e-2 s) and R1
fails on all three files. A reader that zeroes the birth records (or a writer that drops them) frees S's site: the
parcel of step 20 does not count after the read, a third release comes at step 58 (S fails on both files and the IDs).
A writer that puts the materials' totals in the reverse order gives A's section B's 4.059183673469e-04 kg (M), and the
continuation, which reads them back so, differs from the one-go run (R1 on `full.bin`).

It covers IGLOO's own state and files on a frozen gas (`stepdrive`): the parcels, the birth records (leg S: the
own-born count across the read), the sites' pending mass, last release and count, the released totals, the exit and
release records. It does not cover a parent's hand-off at its restart: hydra re-evaluates its face records on the
restored gas at the first step after a restart, where a run in one go hands the lagged ones, so `uGasFace` (and a
computed gas `mdotGas`) can differ at that one step; that is hydra's restart case.

The continuation's first step (global step 201) releases: R1 holds across a release at the read's clock.


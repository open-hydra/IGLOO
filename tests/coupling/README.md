# coupling — the exchange channels

`test_exchange.f90` drives IGLOO as a parent code does: `setup_static` once, then `reset_state` and `solve` per sweep,
the calls of `IGLOO_Mod_Exchange` in between. Each case directory holds an `input.ini` and an `INPUT` link to the
deck it borrows; the driver's argument picks the channel. Its gates are listed at the top of the source; it exits 1
when one fails.

| Case | Deck | Channel |
| :--- | :--- | :--- |
| `exchange-track/` | `combustion/burn-box` | the state the processed mass leaves at (`track_processed`), `gas_rate` |
| `exchange-absorb/` | `standard/drag-stokes` | mass offered to inert drops and absorbed (`add_absorption_rate`) |
| `exchange-remove/` | `standard/drag-stokes` | mass taken off inert drops (`add_removal_rate`) |
| `exchange-births/` | `infrastructure/zero-group-line` | new parcels of a 0-group line (`add_birth_rate`) |
| `exchange-absorb-ord2/` | `standard/drag-stokes` | `exchange-absorb` at gas-order 2, the parcels on faces of the dual cells |
| `exchange-absorb-ord2-off/` | `standard/drag-stokes` | the same, the parcels given 0.3 of a cell off those faces |
| `exchange-remove-ord2/` | `standard/drag-stokes` | `exchange-remove` at gas-order 2 |

Run: `./tests/test.sh coupling`. What they show: [Coupling & Outputs](../../docs/vv/coupling.md#exchange-channels).

## The time-accurate population and the step interface

`../support/stepdrive.f90` plays a gas solver's coupler against `src/lib/coupling/IGLOO_Mod_Step.f90` on the frozen
gas of a case's `INPUT/solfile.tec`: `stepdrive pop|run|offer|begin ...`, its numbers in `OUTPUT/step-log.txt`. Each
`step-*` case is the driver run(s) of its `check.py`, which holds the oracle (`../tools/step_tools.py`: the step log,
the binary population decoder, the closed forms). Deck A (`step-deck-a/`) is a box at rest at 600 K; the events
cases have their own decks.

| Case | Gates | Oracle |
| :--- | :--- | :--- |
| `step-pop/`, `step-pop-nogroup/` | the population file: text with and without the group column, written, read back, written again | the bytes of the binary file decoded against the text; write-read-write a fixed point |
| `step-order-slip/`, `step-order-heat/` | the shared step's order for 1, 2, 3 stages: slip, heat at zero slip, both | the exact discrete factor (Taylor polynomial of $e^{-z}$) to 1e-12; error ratios at halved steps |
| `step-books/`, `step-books-ord2/` | gas + parcels conserve momentum and energy at every stage, gas order 1 and 2 (two blocks, a dual cell across the 101 face); where the deposits land, their sign and value | the driver's gas books with the same rows, to 1e-12; $M v/\tau$ per cell, an eighth per geometry cell at gas order 2 |
| `step-offer/` | `next_step`'s offer, its invariance, `relaxation_time`, `give_step`'s answers | the cell rate bound with Ranz-Marshall at the parcel's Reynolds number |
| `step-offer-ord2/` | the gas-order-2 offer bounds the coupled system: parcels around a cell (2-D and 3-D), across a 101 face (also at a wall), in dual cells with ghost nodes, random populations; the same offer at 1 and 4 threads; the dual cell the offer keeps serves the step's first stage only (`stepdrive reoffer`) | the spectral radius of the linear slip and heat systems with IGLOO's kernels (`../tools/step_bound.py`); the bound's closed form to 1e-12 |
| `step-offer-tie/` | the gas-order-2 offer of parcels on dual nodes (cell centres), each in the dual cell of the face rule (the velocity's side, then the gas velocity's side where the velocity has no component across a face, then the closer centre, then the lowest index; on these uniform decks with the gas at rest the lowest index decides along a face), 2-D and 3-D, moving, along x, at rest, in the ring cells, at rest in a ring cell with the gas ghost ring set to 1e6 before the offer | the bound with each parcel's dual cell chosen by the face rule, to 1e-12; the same OFFERED line 4 ulp either side of the node |
| `step-offer-drag/` | the drag factor: Schiller-Naumann, Newton, Morsi-Alexander (its running maximum), Carlson-Hoglund and Henderson (their table in Re and Ma, at Mach 0.03); Stokes unchanged | one step at the offer against the slip's exact decay, within the tolerance |
| `step-drag-mach/` | the drag factor of Carlson-Hoglund, Henderson, Crowe and Hermsen, a table in the Reynolds and slip Mach numbers (`stepdrive factor`): a bound of the slope along the slip at every point, monotone in both numbers, Henderson's three tiers of Tp/Tg and their notices, the stops above Mach 10 and Tp/Tg 1000, the same factor after a higher tier | the laws' slope by central differences (`../tools/mach_drag.py`, from the drag page) |
| `step-offer-mach/` | the offer under the four laws where their slope exceeds the Mach-0 factor by 1.8 to 2.3 (Mach 0.85 to 8), gas order 1 and 2; two parcels whose largest Reynolds and Mach numbers differ, Henderson at Tp/Tg 25 and 150, the stops above Mach 10 and Tp/Tg 1000, the offer after a population is replaced | the closed-form offer; one step at the offer against the slip's exact decay, within the tolerance |
| `step-offer-cap/` | r1 capped at 0.1, 0.447, 0.463 for 1, 2, 3 stages, one notice where it binds | the closed-form offer to 1e-12 |
| `step-begin/` | a step begun without `give_step` stops | `tools/check_refusal.py` |
| `step-sequence/` | after a completed step, `Shared_Step_Stage`, `Shared_Step_Events` and `Shared_Step_End` without `Shared_Step_Begin` each stop | `tools/check_refusal.py` per call |
| `step-stages/` | a step offered for 3 stages (`next_step(3)`) and begun with 1 stops | `tools/check_refusal.py` |
| `step-pop-cells/` | a binary population whose parcel names a cell outside the mesh, or lies outside its cell, is refused | the refusal text; the valid file runs |
| `step-offer-gas/` | the offer stops on a NaN or non-positive gas temperature, or a NaN conductivity, in a parcel's cell | the stop text; no offer returned |
| `step-pop-binary/` | a binary population named by `[IGLOO-Parameters] population` starts a new run: exit records replaced, the same run as from the text | the notice; the sentinel gone; final population bytes equal |
| `step-radiation/` | a radiating material: the offer's linearised radiation, the stage's exact one, the books | closed-form offer and one-step temperatures; books 1e-12 |
| `step-lost/` | a parcel no cell holds at the end of a step (planted by the driver): bc 0 and one warning for the step | the warning lines; the exit records; live counts |
| `step-stage-gas/` | which gas a stage reads on a non-uniform gas: past a 101 and a 201 face, in the next cell; the order at gas order 2 | a replica of the rows at gas order 1 (1e-12); the exact solution at gas order 2 |
| `step-clock/` | the run's clock: `set_time`, `run_time`, every parcel's time and the exit record's, across a restart and the population key; the stops of `set_time` and `write_population` | sequential sums; bytes against the uninterrupted run; the stop texts |
| `step-zero-time/` | a parcel at time 0 is live (text and binary) | $1 - \Delta t/\tau$ after one step |
| `step-events-e1/`, `step-events-e2/` | end of step: 101 connection, 201 periodic, exit with its record, mirror at a 300 plane | ballistic positions |
| `step-events-e2s/` | a stage state past a symmetry plane is looked up in its mirror image | the same rows in Python (`step_tools.mirror_leg`) |
| `step-restart/` | 10 + 10 steps through a binary population file = 20 steps, exit records included | byte comparison at one thread |
| `step-out-tag/` | the outputs (`writeout`) take `set_output`'s tag and choice: numbered, untagged, none | the names of the files; the bytes of the untagged ones |
| `step-out-midstep/` | a `writeout` inside a step stops | `tools/check_refusal.py` |
| `step-exit-binary/` | binary exit records: one header, rows appended on a continuation, a file of other columns refused | `--to-tec` = the text file, bytes |
| `step-snapshot/` | the parcels in flight at each output, text and binary (deck: `erosion/wall-flux`'s box, ballistic parcels of known fates) | the population file of the same output; the straight lines |
| `step-wall/` | the wall file as window-averaged rates of `[IGLOO-Erosion]`, its conservation, one window against four, a window without a step, threads | the two erosion laws on the straight lines (1e-12); the exit records (1e-13); bytes |
| `step-wall-restart/` | the wall window through the population file (version 2): a restart inside a window and at its end, a version-1 file | bytes; the window decoded; the laws |
| `step-wall-faces/` | wall impacts on two faces of two blocks (a side face, a rotated block) and on a planar 2-D deck; a window naming a face twice | the straight lines through the laws, cells placed by the wall file's nodes (1e-12); the exit records (1e-13) |
| `step-wall-mirror/` | the wall impact after one symmetry plane, or the two of a corner, in the same step (`stepdrive impact`); the erosion it books | the straight line folded by the planes (1e-10 m, 1e-12 of \|v\|); the laws (1e-12); under Stokes drag twins started at the unfolded image (1e-10) and the exact relaxation within the chord's second-order bound |
| `step-chord-walk/` | the end of a step whose chord crosses faces between cells before a wall, an outlet, a plane, a 200 face, a periodic face or a connection, and the stage lookup one to four faces from the step-start cell (`stepdrive impact`) | the straight line continued through the faces, folded and wrapped (1e-10 m, 1e-12 of \|v\|); the laws (1e-12); twins on one-cell decks (1e-10); the exact relaxation within the chord's bound; the stage rows with each stage's gas and deposit in the cell that holds it (1e-12, books and deposits 1e-9) |
| `step-wrap-corner/` | the end of a step whose chord passes a periodic face and a symmetry plane whose image lies past a second plane or an outlet, in both orders, through either face of the periodic pair, at 1 and 4 threads (`stepdrive impact`) | the straight line wrapped by the period and mirrored at the planes: the end state and its slot's cell (1e-12 m, 1e-12 of \|v\|), the exit at the outlet and its face cell (1e-10 m, 1e-12 of \|v\|) |
| `step-reoffer-cell/` | an offer and the drag time (`relaxation_time`) inside a step (after its first stage) rate each parcel on the gas of the cell its stage state lies in, the offer loading that cell: 0 to 4 faces from the start cell, along +x and -x, one parcel that stays beside one that leaves, gas order 1 and 2, on a viscosity that varies by column; a stage state past a symmetry plane, rated at its mirror image | the closed-form offer (Stokes drag: the rate from the cell's viscosity alone) to 1e-12, the drag time to 1e-13; past the plane under Schiller-Naumann, with the drag factor's table, to 1e-7 |
| `step-inj-sites/` | the injection sites at set-up: the steady pinning's points, one site per face cell and group; `fsample`, a cell of loading 0, two families, N = 0, the notices | the sites' keys and points (1e-12 m); the notices |
| `step-inj-refuse/` | the set-up refusals of injection (a code 405 at N > 0, the key absent whatever the loading, N = -1, 2.0 and 1000000000, a Dirac site of radius 0 or negative), N = 999999999 accepted, and a deck with code 405 at N = 0 | the stop texts, no pinning (no step for the radius); the setup notice |
| `step-inj-train/` | the release train of 401 sites: N = 3 at two steps, N = 1, a fixed mass flux G, the Rosin-Rammler law, the text record, a planar slab (one cell layer, an out-of-plane velocity), a gas inflow and a step that change between steps (`stepdrive vary`), gas order 2, two materials; the release and exit records, `injected_totals` | the release rule stepped in Python (`../tools/inj_tools.release_train`): times, masses, IDs, points; each diameter from its parcel's stream; the mass identities to 1e-12 |
| `step-inj-offer/` | a release in the offer of its step, gas order 1 and 2 (the candidate in its dual cell, its first stage's source there); an offer inside a step holds none, after a stage or before the first (`stepdrive reoffer`, `reoffer2`) | the closed-form offer r1 tau_p/(1 + phi) to 1e-12, at gas order 2 through the dual sums; the source's share per cell; the release times of the rule |
| `step-inj-ownborn/` | a population parcel in the injection cell does not hold the site back; its own parcels stopped in the cell do; the parcel IDs' 64-bit limit | the release rule with that parcel not counted; two releases, then none; the last ID 9223372036854775807, then the stop |
| `step-inj-rotation/` | a site of several points releases at them in turn; they are the steady run's points | the release record against the SITE and POINT lines, bit for bit; the steady injection record |
| `step-inj-threads/` | release record, exit record and population file at 1 and 4 threads, Dirac and Rosin-Rammler (a guard) | bytes |
| `step-inj-codes/` | the codes 402, 403, 411 and 413: rate, release velocity and temperature | the release rule at each code's release speed; the Stokes speed ratio over delta; the mass identity to 1e-12 |
| `step-inj-ids/` | the cell rule of a release's ID: two sites at two cadences, a size law that draws | each site's IDs base + s + S k against the release rule; each diameter the first draw of its ID's stream (1e-13) |
| `chord-ahead/` | `chordAhead`, the chord of the residence time: box, sheared cell, one cell layer (unit test `test_chord_ahead`) | closed forms to 1e-13 |
| `step-inj-restart/` | 200 + 200 steps with injection through a version-4 population file = 400 steps, also with a wall window, at gas order 2, on two materials and with the own-born count bound across the read | bytes; the site state and each material's totals decoded |
| `step-inj-v3/` | a file with sites (version 4) refused by other sites, by a run without sites, with trailing bytes, with a site's pending mass, last release or count, a released total or an ID base out of range, with a parcel whose ID its site would give again, with a negative last ID or an unknown sections bit; a site's count and an ID at their largest; releases of a second group; the sites, totals and ID bases after a refused read (`stepdrive readstate`); a version-3 file of IGLOO 2.2.0 and a version-1 file read by an injecting run; the set-up load | the refusal texts, no step; the sites and totals at their reset, each base its group's last ID as the refused read leaves it; the stops' texts; each group's IDs by its own base and sites; the first release after the file's time; the 2.2.0 file's IDs above its lastID |
| `step-inj-wedge/` | 403 sites on an axisymmetric wedge inlet: the sector face's area, the chord in the meridian plane, the releases in the meridian frame | the release rule with the trapezoid areas and the meridian chord (1e-12); the release velocity; the mass identity |
| `step-wedge/` | the shared step on an axisymmetric wedge: stage states and step ends turned into the sector, the deposits and `parcel_totals` in the meridian plane, the books, the order | a replica of the rows with the turns (1e-12); the exact motion in the solid-body swirl: ratios 2, 4, 8 |
| `step-wedge-spin/` | steps that sweep up to 31 sectors: the turn in one rotation, the order, the cells of the deposit | the replica (1e-12); the exact motion; the dual cell of the turned state |
| `step-wedge-offer/` | the offer's drag time with the cell's gas turned to the parcel's azimuth, between steps and inside one | Schiller-Naumann's drag time at the turned slip (1e-12) |
| `step-wedge-pop/` | a text parcel outside the sector turned into it (one notice), a binary slot outside refused, a restart | the turned state (1e-15); the refusal text; bytes of 10 + 10 = 20 steps |
| `step-wedge-wall/` | a step ending past a wall (300) off the axis plane on `wedge-axis-row`'s deck: the mirror image, outside the sector, turned into it; a restart through the population file; a corner cell's step past two walls whose relocation turns at a k-face between them: the image in both planes; a stage lookup that mirrors at a wall and turns at a k-face (a swirl deck with an outer 300, gas order 1) | the closed form: the rows, the image, its turn (1e-12); bytes of 1 + 1 = 2 steps; the corner's image in both planes, its cell, its restart; the stage rate of the wall's image (1e-12) |
| `ta-refuse-*/` (18) | what a time-accurate run refuses at set-up (keys, models, meshes, a bad population file) and `solve` | `tools/check_refusal.py` |

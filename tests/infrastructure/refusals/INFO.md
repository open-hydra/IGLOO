# refusals — setup-time refusals, gated

**Purpose.** IGLOO refuses several inputs with an `error stop` at a single choke point in
`read_cdp_properties` (`src/lib/IO.f90`) — a model its material cannot carry (`liquid-conduction = P2T`
on a material that does not evaporate or has neither `k-liq` nor a `Conductivity` column, or neither `mu-liq` nor a
`Viscosity` column, `boiling = ZGR` on a material that
does not evaporate), a misleading model combination
(`evaporation-interface = LK` with an evaporation model outside CEM, CEM-B, ASM, TC, where LK is inert), and
a `properties.dat` that does not match `phase.txt` (zone count, temperature range). Without a
test, a regression that turns a refusal into a silent default — the failure mode the choke
point exists to prevent — passes the suite.

**Harness.** `igloo_refusal_case(name dir "expected" labels)` in `tests/CMakeLists.txt` runs the
solver and hands its exit code to `tools/check_refusal.py`, which requires ALL of: exit **exactly
the compiler's `error stop` code** — probed at configure time by `tools/stop_code_probe.f90` and
handed over as `IGLOO_ERROR_STOP_RC`: 128 under ifx/ifort, 1 under gfortran (`igloo_e2e_case` fails
every non-zero exit, so a refusal has its own helper); 0 = a plain `stop`
or no refusal, 129–255 = a signal death after the message; the expected text in **`run_err.txt`** — the `error stop` payload, i.e. the string of
the stop that ended the run, never an `[ERROR]` line merely printed to stdout before some other
death; and nothing set up past the choke point — no "Placing particles" (injection), "Compute
particles dynamics" or "Stop condition" line, no `OUTPUT/*.dat`. **Non-vacuity proven**: the same
tool on drag-stokes's own output fails on every count (exit 0, no payload, injected, integrated,
output written).

| case | fixture (all else = `drag-stokes`) | expected `error stop` payload |
|---|---|---|
| `refuse-p2t` | `INPUT/` symlinked; `[IGLOO-Physics] liquid-conduction = P2T` on a material that does not evaporate | `liquid-conduction=P2T requires an evaporating material` |
| `refuse-p2t-kliq` | `d2law`'s case, `INPUT/` symlinked: `liquid-conduction = P2T` on an evaporating material without `k-liq` or a `Conductivity` column | `IGLOO: liquid-conduction = P2T requires k-liq` |
| `refuse-p2t-muliq` | `d2law`'s case, own `phase.txt` (`A 1 k-liq=0.6`): `liquid-conduction = P2T` without `mu-liq` or a `Viscosity` column | `IGLOO: liquid-conduction = P2T requires mu-liq` |
| `refuse-p2t-mu-zero` | `khrt-evap-frozen`'s case, own `phase.txt` (`A 1 k-liq=0.6`): a breaking P2T material without `mu-liq` or a `Viscosity` column | `IGLOO: breakup = Reitz-KHRT requires mu-liq` |
| `refuse-kliq-column-both` | `temp-relax-p2t`'s case, own `properties.dat`: `k-liq` on the line beside a `Conductivity` column | `IGLOO: k-liq given both on the material line and as a properties.dat column` |
| `refuse-muliq-column-both` | `temp-relax-p2t`'s case, own `properties.dat`: `mu-liq` on the line beside a `Viscosity` column | `IGLOO: mu-liq given both on the material line and as a properties.dat column` |
| `refuse-zgr` | `INPUT/` symlinked; `[IGLOO-Physics] boiling = ZGR` on a material that does not evaporate | `boiling=ZGR requires an evaporating material` |
| `refuse-lk-d2law` | `INPUT/` symlinked; `evaporation = d2-law` + `evaporation-interface = LK` (the `evaporation-interface = LK` guard fires before the constants are asked for) | `evaporation-interface=LK needs evaporation in` |
| `refuse-lk-alpha-e` | `burn-box`'s case, own `phase.txt` (`A 1`): `evaporation-interface = LK` without `alpha-e` | `IGLOO: evaporation-interface = LK requires alpha-e` |
| `refuse-properties-zones` | own `INPUT/`: drag-stokes's `bc.txt`/`solfile.tec`, two-mat's `phase.txt` (A, B), the ONE-zone `common/properties.dat`; `input.ini` also carries two-mat's `[GPB-Phase2]` | `zone count /= number of materials` |
| `refuse-properties-range` | as above with zone B cut to 3000 rows | `zones do not share one temperature range` |
| `refuse-properties-two-enthalpy` | own 10-row `INPUT/properties.dat` whose header names `"Enthalpy"` and `"Enthalpy_abs"` | `the enthalpy datum is ambiguous` |
| `refuse-properties-bad-row` | own 10-row `properties.dat`, row 3's enthalpy typed `375O.000000` (a letter O) | `unreadable rows: line 7 does not hold 4 numbers` |
| `refuse-properties-psat` | tc-box (`bc.txt`/`solfile.tec` symlinked), its table on 1..1000 K plus a `"Psat"` column = its Clausius-Clapeyron line (`tools/make_psat_table.py --anchors 500 0.018150089922984093 600 1.0`, the first ratio `exp(-Lv Mv/Ru (1/500 - 1/600))`) with the 549 K and 550 K values swapped | `Psat column: a pressure that decreases with T` |
| `refuse-pure2d-mesh` | own `INPUT/solfile.tec`: `planar-slab`'s gas file reduced to its first node plane, `K=1` (`python3 make_pure2d.py`, run from this directory); `planar-slab`'s `bc.txt` and settings | `IGLOO: a pure 2D mesh (one node plane) is not supported: give IGLOO the mesh of one cell layer` — refused at mesh import (`allocation.f90`): ORION reads the one-plane zone as a block of `Nk = 0` cells |
| `refuse-pure2d-bc` | own `INPUT/bc.txt`: `planar-slab`'s records of faces 1–4 with 5-integer headers `b i j f code`, as ATLAS writes a pure-2D mesh (`make_pure2d.py`); `planar-slab`'s gas file and settings | `IGLOO: bc.txt has 5 header integers (a pure 2D ATLAS file): give IGLOO the boundary file of the one-cell-layer mesh` — refused from the first header in `read_cdp_bc_file` |
| `refuse-bc-copies` | own `INPUT/`: `phase.txt` `A 3` (three families), `two-fam-bc`'s two-copy `bc.txt`, `common/properties.dat` — 2500 records where one copy (1250) or one per family (3750) is readable | `IGLOO: bc.txt record count is neither one copy nor one copy per family` — refused in `read_cdp_bc_file`, which prints the three counts |
| `refuse-bc-copy-order` | own `INPUT/`: `two-fam-bc`'s file with two face-3 headers of copy 2 exchanged (`python3 ../../two-fam-bc/make_fixture.py --swap`, run from the case directory), `two-mat`'s `phase.txt`/`properties.dat` | `IGLOO: bc.txt family copies do not repeat the faces of copy 1` — the codes still line up, only the header integers differ (`family 2 of block 1 ... at record 51`) |
| `refuse-chimera-counts` | own `INPUT/` (`python3 make_chimera.py`, run from this directory): a box of two overlapping blocks joined by chimera (102) faces (`tools/make_box_case.py --nx 8 --ny 2 --nz 2 --blocks 2 --overlap 1 --families 2`), the counts line of block 1's first chimera record holding three integers | `IGLOO: chimera donor counts line is not two non-negative integers` — refused at the first scan of the file |
| `refuse-chimera-donor-line` | the same box, the first donor line of that record holding three integers and a weight | `IGLOO: chimera donor line is not four integers and a weight` |
| `refuse-chimera-donor-cell` | the same box, that donor naming cell i = 99 of block 2 (5 cells along x) | `IGLOO: chimera donor list names a cell outside the donor block` |
| `refuse-chimera-weights` | the same box, that donor's weight 0.9 (its layer sums to 0.9) | `IGLOO: chimera donor list is not normalised` |
| `refuse-chimera-copies` | the same box, copy 2 of that record writing the counts `2 0` against copy 1's `1 1` (the same number of payload lines) | `IGLOO: bc.txt family copies do not repeat the chimera donor counts of copy 1` |
| `refuse-cut-code` | the same box, unspoiled, every chimera record of block 1 written with the cut-overlap code 105 and every one of block 2 with 106 (the payload lines of a 102 kept) | `IGLOO: cut.txt: INPUT/cut.txt is missing: bc.txt holds cut-overlap (105/106) records` — refused once the bc file is read |
| `refuse-cut-code-106` | the same box, every chimera record written with 106 (`solfile.tec` a link to `cut-code`'s) | the same text, the records all 106 |
| `refuse-cut-box-cross` | own `INPUT/` (`python3 make_cut.py`, run from `refusals/`; the case sits in `infrastructure/cut-box-cross`): drag-stokes's box (60 x 5 x 5 cells, the inlet 401 on face 1) as G, block 1, cut by H = x in [20 dx, 30 dx] (block 2, 10 x 5 x 5 cells on G's grid lines; faces 1 and 2 on the cut, 105; its lateral faces on G's walls, 400): G's cells 21-30 retired, 20 and 31 cut and wholly open (`tools/make_cut_case.py cross`). Set-up line: 50 owner facelets, 0 cut-block facelets, 50 cut cells (0 groups), 250 retired cells | `IGLOO: boundary code 105/106 (cut-overlap) is not supported by this version` — every check of the cut passed |
| `refuse-cut-shift` | own `INPUT/` (make_cut.py): the box cut by H = x in [20.3 dx, 30.3 dx]: G's cell 21 open 0.3 merged with 20 (25 groups held by cell 20), 22-30 retired, 31 open 0.7 (`make_cut_case.py shift`). Set-up line: 50, 0, 50 (25 groups), 225 | `IGLOO: boundary code 105/106 (cut-overlap) is not supported by this version` — every check of the cut passed |
| `refuse-cut-end` | own `INPUT/` (make_cut.py): G = x in [0, 32 dx] (block 2, the inlet on face 1) ends inside H = x in [28.3 dx, 60.3 dx] (block 1): G's cell 29 open 0.3 merged with 28, 30-32 retired, G's face 2 written 106 (`make_cut_case.py end`). Set-up line: 25, 25, 25 (25 groups), 75 | `IGLOO: boundary code 105/106 (cut-overlap) is not supported by this version` — every check of the cut passed |
| `refuse-cut-end3` | own `INPUT/` (make_cut.py): `cut-end`'s mesh and a third block (block 3, x in [61 dx, 65 dx], 4 x 5 x 5 cells, every face 400) in no pair (`make_cut_case.py end3`). Set-up line: 25, 25, 25 (25 groups), 75 | `IGLOO: boundary code 105/106 (cut-overlap) is not supported by this version` |
| `refuse-cut-donor-face` | `cut-end`'s mesh, the first 106 record's first donor written as H's face ghost (index 0 along x, one index outside): accepted | `IGLOO: boundary code 105/106 (cut-overlap) is not supported by this version` — every check of the cut passed |
| `refuse-cut-partner-vol-in` | `cut-shift`'s mesh, the volume of partner 20 written (1 + 5e-10) V, inside the tolerance (1e-9 relative): accepted | `IGLOO: boundary code 105/106 (cut-overlap) is not supported by this version` |
| `refuse-cut-stray` | `cut-shift`'s mesh, its 105/106 records written 400 (payloads dropped): a cut file beside a bc file without them | `IGLOO: cut.txt: INPUT/cut.txt is present but bc.txt holds no cut-overlap (105/106) record` |
| `refuse-cut-mixed` | `cut-shift`'s mesh, the first 400 facelet of G written as a 102 record with one donor in H (a valid chimera record) | `IGLOO: chimera (102) and cut-overlap (105/106) records in one bc.txt are not supported` |
| `refuse-cut-pairs-empty` | `cut-shift`'s mesh, its cut file written with its five sections empty (`PAIRS 0` to `RETIRED 0`) beside the 105/106 records | `IGLOO: bc.txt: a 105 facelet (block 2 face 1 cell (1,1)) is on a block that cuts no block (PAIRS)` |
| `refuse-cut-version` | `cut-shift`'s mesh, line 1 `CUT 2` | `IGLOO: cut.txt: format version 2: this version reads CUT 1` |
| `refuse-cut-syntax` | `cut-shift`'s mesh, the header `FACES <n>` written `FACE <n>` | `IGLOO: cut.txt: line 306: cannot read the line FACES <count>` |
| `refuse-cut-cell-range` | `cut-shift`'s mesh, the first CELLS line's i written 61 (60 cells) | `IGLOO: cut.txt: CELLS line 6: cell out of range (block 1 cell 61 1 1)` |
| `refuse-cut-cell-twice` | `cut-shift`'s mesh, the first CELLS line written twice | `IGLOO: cut.txt: CELLS line 7: block 1 cell 20 1 1 is listed twice` |
| `refuse-cut-vopen` | `cut-shift`'s mesh, the open volume of cut cell 21 written 1.5 V | `IGLOO: cut.txt: block 1 cell 21 1 1: open volume 3.750000E-07 outside (0, V = 2.500000E-07]` |
| `refuse-cut-vopen-zero` | `cut-shift`'s mesh, the open volume of cut cell 21 written 0 | `IGLOO: cut.txt: block 1 cell 21 1 1: open volume 0.000000E+00 outside (0, V = 2.500000E-07]` |
| `refuse-cut-partner-vol` | `cut-shift`'s mesh, the volume of partner 20 written (1 + 2e-9) V | `IGLOO: cut.txt: block 1 cell 20 1 1: volume 2.500000E-07 is not this mesh's 2.500000E-07 (relative difference 2.00E-09)` |
| `refuse-cut-face-twice` | `cut-shift`'s mesh, the first FACES line written twice | `IGLOO: cut.txt: FACES line 308: block 1 face 1 21 1 1 is listed twice` |
| `refuse-cut-piece-cell` | `cut-shift`'s mesh, the first piece's cell of G written as an untouched cell (1, 1, 1) | `IGLOO: cut.txt: piece 1 names a cell of G that is not cut (block 1 cell 1 1 1)` |
| `refuse-cut-piece-face` | `cut-shift`'s mesh, the first piece's facelet of H written as facelet (1, 1) of H's face 3 (a wall, 400) | `IGLOO: cut.txt: piece 1 names a facelet of H that is not 105 (block 2 face 3 cell (1,1))` |
| `refuse-cut-piece-nopair` | `cut-end3`'s mesh, the first piece's cell of G written as cell (1, 1, 1) of block 3, in no pair | `IGLOO: cut.txt: piece 1: block 1 does not cut block 3 (PAIRS)` |
| `refuse-cut-retired-twice` | `cut-shift`'s mesh, the first RETIRED record written twice | `IGLOO: cut.txt: RETIRED line 532: block 1 cell 22 1 1 is listed twice` |
| `refuse-cut-retired-edge` | `cut-shift`'s mesh, the first RETIRED record's first donor written as H's edge ghost (0, 0, 1) | `IGLOO: cut.txt: RETIRED donor (block 2 cell 0 0 1) is neither a cell of block 2 nor of its first ghost layer across one face` |
| `refuse-cut-retired-donor` | `cut-shift`'s mesh, the first RETIRED record's first donor written as a retired cell of G | `IGLOO: cut.txt: RETIRED donor (block 1 cell 22 1 1) is a retired cell` |
| `refuse-cut-retired-donor-cut` | `cut-shift`'s mesh, the first RETIRED record's first donor written as G's untouched cell (1, 1, 1): a donor in the cut block itself | `IGLOO: cut.txt: RETIRED donor (block 1 cell 1 1 1) is not in a block that cuts block 1` |
| `refuse-cut-weights-range` | `cut-shift`'s mesh, the first RETIRED record's two weights written -0.25 and 1.25 (their sum kept) | `IGLOO: cut.txt: RETIRED line 529: a weight of block 1 cell 22 1 1 is outside [0, 1]` |
| `refuse-cut-weights-sum` | `cut-shift`'s mesh, the first RETIRED record's first weight raised by 0.1 (0.3 to 0.4, inside [0, 1]) | `IGLOO: cut.txt: RETIRED line 529: the weights of block 1 cell 22 1 1 do not sum to 1` |
| `refuse-cut-weights-scale` | `cut-shift`'s mesh, the first RETIRED record's first weight raised by 1e-9 (inside [0, 1]): the sum's tolerance, 1e-12 | `IGLOO: cut.txt: RETIRED line 529: the weights of block 1 cell 22 1 1 do not sum to 1` |
| `refuse-cut-retired-gap` | `cut-shift`'s mesh, the first RETIRED record dropped | `IGLOO: cut.txt: the retired cells and the RETIRED records differ (block 1 cell 22 1 1)` |
| `refuse-cut-group-pair` | `cut-shift`'s mesh, cut cell 21 written without a group: group 1 holds partner 20 alone | `IGLOO: cut.txt: group 1 is not a pair of one cut cell below half open and one partner` |
| `refuse-cut-small-alone` | `cut-shift`'s mesh, cut cell 21 (open 0.3) written without a group and partner 20 dropped from CELLS | `IGLOO: cut.txt: block 1 cell 21 1 1: open fraction 0.3000000000 below 0.5 and no group` |
| `refuse-cut-uncut-retired` | `cut-shift`'s mesh, cut cell 21 and partner 20 dropped from CELLS and PIECES: retired cell 22 borders an untouched cell | `IGLOO: cut.txt: block 1 cell 22 1 1 is retired beside a cell that is neither cut nor retired` |
| `refuse-cut-donor105-range` | `cut-shift`'s mesh, the first 105 record's first donor written as a cell of H itself | `IGLOO: bc.txt: a 105 donor (block 2 cell 20 1 1) is not a cell of another block of the mesh` |
| `refuse-cut-donor105` | `cut-shift`'s mesh, the first 105 record's first donor written as a retired cell of G | `IGLOO: bc.txt: a 105 donor (block 1 cell 22 1 1) is a retired cell` |
| `refuse-cut-donor105-member` | `cut-shift`'s mesh, the first 105 record's donor 20, the holder of its group, written as 21, the group's other member | `IGLOO: bc.txt: a 105 donor (block 1 cell 21 1 1) is a group's member other than its holder` |
| `refuse-cut-donor105-empty` | `cut-shift`'s mesh, the first 105 record written with an empty layer 1 (counts `0 2`) | `IGLOO: bc.txt: a 105 facelet (block 2 face 1 cell (1,1)) has no layer-1 donor` |
| `refuse-cut-donor105-nopair` | `cut-end3`'s mesh, the first 105 record's first donor written as cell (1, 1, 1) of block 3, in no pair | `IGLOO: bc.txt: a 105 donor (block 3 cell 1 1 1) is not in a block that block 1 cuts` |
| `refuse-cut-donor-edge` | `cut-end`'s mesh, the first 106 record's first donor written as H's edge ghost (0, 0, 1) | `IGLOO: bc.txt: a 106 donor (block 1 cell 0 0 1) is neither a cell of block 1 nor of its first ghost layer across one face` |
| `refuse-cut-donor106-nopair` | `cut-end3`'s mesh, the first 106 record's first donor written as cell (1, 1, 1) of block 3, in no pair | `IGLOO: bc.txt: a 106 donor (block 3 cell 1 1 1) is not in a block that cuts block 2` |
| `refuse-cut-facelet106-nopair` | `cut-end3`'s mesh, block 3's first facelet (face 1, (1, 1)) written 106 with the first 106 record's payload | `IGLOO: bc.txt: a 106 facelet (block 3 face 1 cell (1,1)) is on a block no block cuts (PAIRS)` |
| `refuse-cut-weights105` | `cut-shift`'s mesh, the first 105 record's first layer-1 weight raised by 1e-9 | `IGLOO: bc.txt: the layer-1 donors of a 105 facelet (block 2 face 1 cell (1,1)) do not sum to 1` |
| `refuse-cut-inlet-covered` | `cut-end`'s mesh, G's face 3 written as an inlet (401): its facelet on cut cell 29 is partly covered by H (a boundary face in FACES) | `IGLOO: block 2 face 3 cell (29,1): an inlet facelet is covered by block 1 (cut-overlap): not supported` |
| `refuse-cut-inlet-covered-411` | `cut-end`'s mesh, G's face 3 written as an inlet of code 411 (the 401's payload, field 2 read as the injection length, 0.1 m): its facelet on cut cell 29 is partly covered by H | `IGLOO: block 2 face 3 cell (29,1): an inlet facelet is covered by block 1 (cut-overlap): not supported` |
| `refuse-cut-inlet-retired` | `cut-end`'s mesh, the facelets of G's face 3 on retired cells written as an inlet (401) | `IGLOO: block 2 face 3 cell (30,1): an inlet facelet is covered by block 1 (cut-overlap): not supported` |
| `refuse-periodic-not-mutual` | own `INPUT/` (`python3 make_periodic.py`, run from this directory): a box with faces 3/4 a periodic pair (`tools/make_box_case.py --nx 8 --ny 2 --nz 2 --periodic-y`) whose face-4 records are all header-only 400, so no face-3 facelet's partner names it back | `IGLOO: a 101/201 connection is not mutual: the partner cell does not name this cell` — refused when the field mollifier's link table is built |
| `refuse-ord2-orient` | own `INPUT/` (`python3 make_ord2.py`, run from this directory): a box of two blocks joined by 101 faces (`tools/make_box_case.py --nx 8 --ny 2 --nz 2 --blocks 2`) at `gas-order = 2`, block 1's first 101 record carrying the orientation `-1 0 0 1`: the face corners it names lie one cell from the partner's | `IGLOO: 101 orientation disagrees with the partner cells` — refused when the dual cells of the interface vertices are joined (`allocation.f90`) |
| `refuse-ord2-slab` | the same generator on a one-layer box (`--nz 1`), that record carrying `1 1 0 1` (d12 = 1) | `IGLOO: 101 orientation mixes the slab direction on a one-layer mesh` |
| `refuse-ord2-periodic-orient` | own `INPUT/` (`python3 make_ord2.py`): a one-block box whose faces 3/4 are a periodic pair (`tools/make_box_case.py --nx 8 --ny 2 --nz 2 --periodic-y`) at `gas-order = 2`, block 1's first 201 record (face 3) carrying `-1 0 0 1`: the face corners it names lie one cell from the partner's, modulo the periodic offset | `IGLOO: 201 orientation disagrees with the partner cells` — refused when the dual cells of the periodic face's vertices are joined (`allocation.f90`) |
| `refuse-ord2-periodic-slab` | the same box on one layer (`--nz 1`), that record carrying `1 1 0 1` (d12 = 1) | `IGLOO: 201 orientation mixes the slab direction on a one-layer mesh` |
| `refuse-drag-token` | `drag = no-such-drag-law` | `IGLOO: unknown drag model` |
| `refuse-heat-token` | `heat-transfer = no-such-nusselt-law` | `IGLOO: unknown heat model` |
| `refuse-breakup-token` | `breakup = no-such-breakup-model` | `IGLOO: unknown breakup model` |
| `refuse-evaporation-token` | `evaporation = no-such-evaporation-model` | `IGLOO: unknown evaporation model` |
| `refuse-phase-missing` | `phase = nosuch`, no `INPUT/nosuch-phase.txt` | `IGLOO: cannot open the phase file` (the log names the file) |
| `refuse-phase-token` | own `INPUT/phase.txt` (`A 1 no-such-key=1`), drag-token's `bc.txt`/`solfile.tec` symlinked | `IGLOO: unknown per-material key in the phase file` |
| `refuse-phase-token-real` | `drag-stokes`'s case, own `phase.txt`: `alpha-e=one` on the line | `IGLOO: a constant of a material is not one finite real number` |
| `refuse-phase-model` | `drag-stokes`'s case, own `phase.txt`: a model on the line (`A 1 breakup=TAB`) | `IGLOO: a model on the material line of the phase file` |
| `refuse-tab-method` | `tab-e2e`'s case, own `phase.txt`: `method=3` on the line of a TAB material | `IGLOO: TAB method must be 1 or 2` |
| `refuse-breakup-section-key` | `drag-stokes`'s case, own `phase.txt`: `method = 2` in `[IGLOO-Physics]` | `IGLOO: unknown key in a section of input.ini` |
| `refuse-gas-order` | `gas-order = 3` | `IGLOO: gas-order must be 1 or 2` |
| `refuse-out-file` | `out-file = nonsense` | `IGLOO: unknown out-file token` (accepted: E, S, E+S, ALL -- `ALL` is what hydra's MI2 cases write; `two-mat` runs it) |
| `refuse-ode-solver` | `ode-solver = H-radau5` | `IGLOO: unknown ode-solver` |
| `refuse-max-inner-iter` | `max-inner-iter = 0` (a segment capped before its first solver call) | `IGLOO: max-inner-iter must be at least 1` |
| `refuse-boiling-temperature-both` | tc-box (`INPUT/` symlinked) with `boiling-temperature` and `Tboil` both in `[IGLOO-Evaporation]` | `give boiling-temperature or its alias Tboil, not both` |
| `refuse-boiling-pressure` | `d2law`'s case, `INPUT/` symlinked: `boiling-pressure = 0.0` | `IGLOO: boiling-pressure must be > 0` |
| `refuse-boiling-pressure-noevap` | `drag-stokes`'s case, `INPUT/` symlinked: `boiling-pressure = -1.0` on a material that does not evaporate: the value of a constant is checked whatever the models | `IGLOO: boiling-pressure must be > 0` |
| `refuse-solid-hfus` | `drag-stokes`'s case, own `phase.txt`: `solidification = on` without `h-fus` | `IGLOO: solidification = on requires h-fus` |
| `refuse-solid-cpsolid` | `drag-stokes`'s case, own `phase.txt`: `solidification = on` without `cp-solid` | `IGLOO: solidification = on requires cp-solid` |
| `refuse-solid-tmelt` | `drag-stokes`'s case, own `phase.txt`: `solidification = on` without `T-melt` | `IGLOO: solidification = on requires T-melt` |
| `refuse-solid-tnuc` | `drag-stokes`'s case, own `phase.txt`: `T-nuc=2400` above `T-melt=2327` | `solidification=on requires T-nuc < T-melt` |
| `refuse-solid-evap` | `drag-stokes`'s case, own `phase.txt`: `solidification = on` with `evaporation = CEM` | `solidification=on is exclusive with evaporation` |
| `refuse-solid-comb` | `drag-stokes`'s case, own `phase.txt`: `solidification = on` with `combustion = Beckstead` | `solidification=on with combustion is not supported` |
| `refuse-rho-solid` | `drag-stokes`'s case, own `phase.txt`: `rho-solid=-1` | `IGLOO: rho-solid must be >= 0` |
| `refuse-wedge-offcentre` | a generated wedge whose k-planes sit at 0 and +1° (`tools/make_wedge_case.py --theta0-deg 0.5 --nx 4 --nr 4`) | `IGLOO: wedge sector must be centred on the azimuth origin (k-planes at -+delthe/2)` — refused at mesh import (`allocation.f90`), not at the properties choke point |
| `refuse-psd-missing` | own `INPUT/bc.txt` (`tools/make_box_case.py --law 0.0 tables/psd.dat`, shared by the six table cases below), no table | `IGLOO: size-distribution file not found` — after trying `tables/psd.dat` and `INPUT/psd.dat` (both printed) |
| `refuse-psd-line-long` | own `bc.txt`: every inlet payload line padded to 600 characters with blanks between columns 7 and 8 | `IGLOO: bc.txt inlet payload line too long` — a line that fills the 512-character buffer |
| `refuse-psd-token-long` | own `bc.txt`: column 8 a path of 256 characters | `IGLOO: bc.txt inlet payload token too long` — a token that fills the 256-character buffer |
| `refuse-psd-law-typo` | own `bc.txt`: column 8 `lognorml` | `IGLOO: unsupported distribution law` — neither a law name nor the name of a file (no `lognorml`, no `INPUT/lognorml`) |
| `refuse-psd-unsorted` | `INPUT/psd.dat` radii 5, 4, 6 µm | `IGLOO: size-distribution file: the radii must increase` |
| `refuse-psd-negative` | a mass fraction of −0.3 | `IGLOO: size-distribution file: a mass fraction is negative` |
| `refuse-psd-three-col` | a data line `5.0e-6 0.3 1.0` | `IGLOO: size-distribution file: a data line must hold exactly two finite numbers` |
| `refuse-psd-empty` | comment and blank lines only | `IGLOO: size-distribution file holds no data rows` |
| `refuse-psd-radius-zero` | a first radius of 0 | `IGLOO: size-distribution file: a radius is not positive` |
| `refuse-psd-mass-zero` | every mass fraction 0 | `IGLOO: size-distribution file: the mass fractions sum to zero` |
| `refuse-comb-brk` | `burn-box`'s case, `INPUT/` symlinked: `combustion = Beckstead` with `breakup = TAB` | `combustion=Beckstead with breakup is not supported` |
| `refuse-comb-kburn` | `burn-box`'s case, own `phase.txt`: `combustion = Beckstead` without `K-burn` | `IGLOO: combustion = Beckstead requires K-burn` |
| `refuse-comb-nburn` | `burn-box`'s case, own `phase.txt`: `n-burn=3.0` | `IGLOO: n-burn must be in (0, 3)` |
| `refuse-comb-xeff` | `burn-box`'s case, own `phase.txt`: `X-eff=0.5`, a removed constant | `IGLOO: a removed constant` |
| `refuse-yinf-removed` | `lk-d2law`'s case, `[IGLOO-Evaporation] vapour-mass-fraction = 0` | `IGLOO: a removed constant` |
| `refuse-carried-unknown` | `burn-box`'s case, own `phase.txt`: `carried=Al2O3`, no material of the phase file | `IGLOO: the carried material is no material of the phase file` |
| `refuse-carry-no-share` | `burn-box`'s case, own `phase.txt`: `carry = constant` without `share` | `IGLOO: carry = constant requires share` |
| `refuse-direct-no-tburn` | `burn-box`'s case, own `phase.txt`: `combustion = direct` without `T-burn`, though `boiling-temperature` is given | `IGLOO: combustion = direct requires T-burn` |
| `refuse-comb-qcomb` | `burn-box`'s case, own `phase.txt`: `combustion = Beckstead` with `q-comb=0` on the line, where 0 is "not given" | `IGLOO: combustion = Beckstead requires q-comb` |
| `refuse-carry-no-carried` | `burn-box`'s case, own `phase.txt`: `carry = constant` without `carried` | `IGLOO: carry requires carried` |
| `refuse-carry-no-yield` | `burn-box-cap`'s case, own `phase.txt`: `carry = constant` without `yield` | `IGLOO: carry requires yield` |
| `refuse-carry-varcp` | `burn-box-cap`'s case, own `properties.dat`: a carried material whose `Cp` rises 0.01 J/(kg·K) per K | `a carrying material requires a constant cp and density` |
| `refuse-carry-relative` | `burn-box-cap`'s case, own `properties.dat`: a carrying material with a relative enthalpy table | `a carrying material requires the absolute enthalpy datum (an Enthalpy_abs column)` |
| `refuse-carry-law-token` | `burn-box-cap`'s case, own `phase.txt`: `carry = Gallier`, no law | `IGLOO: unknown carry law` |
| `refuse-carry-law-noburn` | `burn-box-cap`'s case, own `phase.txt`: `carry = Gallier21 none` without a burning model | `IGLOO: carry requires combustion=Beckstead` |
| `refuse-section-q-comb` | `burn-box`'s case, own `phase.txt`: `q-comb` in `[IGLOO-Physics]` | `IGLOO: unknown key in a section of input.ini` |
| `refuse-section-key` | `burn-box`'s case, own `phase.txt`: `mollify`, a key of `[IGLOO-Numerics]`, in `[IGLOO-IO]` | `IGLOO: unknown key in a section of input.ini` |
| `refuse-section-twice` | `burn-box`'s case, own `phase.txt`: `[IGLOO-Numerics]` given twice (FiNeR reads the first) | `IGLOO: a section of input.ini is given twice` |
| `refuse-section-old` | `burn-box`'s case, own `phase.txt`: the keys in `[IGLOO-General]`, `[IGLOO-ODE]` and `[IGLOO-Models]` | `IGLOO: a section of input.ini is not read` |
| `refuse-properties-section` | `burn-box`'s case, own `phase.txt`: the section `[IGLOO-Properties]`, which earlier versions read (the log gives each key's new name) | `IGLOO: a section of input.ini is not read` |
| `refuse-models-words` | `burn-box`'s case, own `phase.txt`: `solidification = on off` for three materials | `IGLOO: too few words in a key of [IGLOO-Physics]` |
| `refuse-models-file` | `burn-box`'s case, own `phase.txt` and `models.txt`: an `INPUT/models.txt`, which earlier versions read | `IGLOO: the models file is not read` |
| `refuse-constant-key` | `burn-box`'s case, own `phase.txt`: `[IGLOO-Breakup] Ctua = 40`: an optional constant misspelt would take its default | `IGLOO: unknown key in a section of constants` |
| `refuse-constant-twice` | `burn-box`'s case, own `phase.txt`: `K-burn` twice on the line | `IGLOO: a constant given twice on a material line` |
| `refuse-constant-inf` | `burn-box`'s case, own `phase.txt`: `[IGLOO-Combustion] q-comb = Inf` | `IGLOO: a constant of a material is not one finite real number` |
| `refuse-constant-comma` | `burn-box`'s case, own `phase.txt`: `K-burn=4.5e-07,5` on the line (a list-directed read stops at the comma) | `IGLOO: a constant of a material is not one finite real number` |
| `refuse-constant-nan` | `burn-box`'s case, own `phase.txt`: `K-burn=NaN` on the line, of a material that does not burn | `IGLOO: a constant of a material is not one finite real number` |
| `refuse-carried0-range` | `burn-box-cap`'s case, own `phase.txt`: `carried-0=1.0` (a particle without metal) | `IGLOO: carried-0 must be in [0, 1)` |
| `refuse-brk-sigma` | `tab-e2e`'s case, `INPUT/` symlinked: a breaking material without `sigma` or a `Sigma` column | `IGLOO: breakup = TAB requires sigma` |
| `refuse-brk-mu` | `tab-e2e`'s case, `INPUT/` symlinked: a breaking material without `mu-liq` or a `Viscosity` column | `IGLOO: breakup = TAB requires mu-liq` |
| `refuse-sigma-nm` | `tab-e2e`'s case, `INPUT/` symlinked: `sigma = 0.072 0.072` for one material | `IGLOO: a constant needs one value per material` |
| `refuse-sigma-both` | `pe-sigma-table`'s case, own `phase.txt`: `sigma` on the line beside the `Sigma` column | `IGLOO: sigma given both on the material line and as a properties.dat column` |
| `refuse-sigma-column` | `pe-sigma-table`'s case with its own `properties.dat`, the `Sigma` column at −0.01 N/m on the 320 K row (`bc.txt`, `solfile.tec` symlinked to `pilch-erdman-e2e`'s) | `Sigma column: a value that is not positive` |
| `refuse-emissivity-column-both` | `rad-cool`'s case, own `phase.txt` and `properties.dat`: `emissivity` on the line beside the `Emissivity` column | `IGLOO: emissivity given both on the material line and as a properties.dat column` |
| `refuse-emissivity-column` | `standard/rad-cool` without `[IGLOO-Phase] emissivity`, its own `properties.dat` as above with the `Emissivity` column 0 at 1000 K | `Emissivity column: zero on some rows and not on others` |
| `refuse-bc-legacy` | own `INPUT/bc.txt`: `drag-stokes`'s with every code in the legacy single-digit schema (401 → 4, 400 → 1; `python3 make_bc_refusals.py`, run from this directory) | `IGLOO: bc.txt line is not six integers with a 3-digit code` |
| `refuse-bc-empty-payload` | own `INPUT/bc.txt`: `drag-stokes`'s with the first inlet payload line empty (`make_bc_refusals.py`) | `IGLOO: bc.txt inlet payload line is empty` |
| `refuse-body-accel` | `body-force` (`INPUT/` symlinked) with `body-accel = 0.0 -200.0` | `body-accel: expected 3 values (gx gy gz)` |
| `refuse-plane-x` | `INPUT/` symlinked; `plane-x = abc` | `IGLOO: [IGLOO-IO] plane-x must be a list of x positions [m]` |
| `refuse-plane-x-empty` | `INPUT/` symlinked; `plane-x =` with nothing after the `=` | `IGLOO: [IGLOO-IO] plane-x is empty` |
| `refuse-scatter-floor-sign` | `INPUT/` symlinked to `drag-stokes`'s; `scatter-floor = -1` | `IGLOO: [IGLOO-IO] scatter-floor must be a number >= 0` |
| `refuse-scatter-floor-count` | `INPUT/` symlinked to `drag-stokes`'s; `scatter-floor = 1 2` (FiNeR reads a list's first value with no error) | `IGLOO: [IGLOO-IO] scatter-floor must be a number >= 0` |
| `refuse-bc-no-g` | own `INPUT/bc.txt`: `drag-stokes`'s as written before ATLAS's mixture rule over the dispersed phases (401 lines of nine fields, field 1 `krho`, no G); drag-stokes's `solfile.tec`, `common/phase.txt` and `common/properties.dat` | `IGLOO: bc.txt 401 line without G (an ATLAS before the mixture rule): regenerate it` — refused in `read_cdp_bc_file` at the first 401 line, the file named first (a `krho` sum of 1 or more is ATLAS's to refuse) |
| `refuse-krho-negative` | own `INPUT/bc.txt`: `drag-stokes`'s with every inlet field 1, krho/(1 − krho_tot), negated (`make_bc_refusals.py`) | `IGLOO: bc.txt 401 inlet: krho/(1 - krho_tot) and G must be finite and >= 0` — refused after the file is read, the cell, its smallest field 1 (−0.515) and its smallest G (0) printed first |
| `refuse-bc-delta-negative` | own `INPUT/bc.txt`: `drag-stokes`'s with every inlet recoded 411 (a 401 whose field 2 is the injection length δ) and field 2 −1e-3 m (`make_bc_refusals.py`) | `IGLOO: bc.txt 411/413 inlet: field 2 (delta) must be a finite number > 0` — refused in `read_cdp_bc_file` at the first 411 line, its record, block, face, cell, copy and field printed first |
| `refuse-bc-delta-zero` | as `refuse-bc-delta-negative`, field 2 0 | `IGLOO: bc.txt 411/413 inlet: field 2 (delta) must be a finite number > 0` |
| `refuse-bc-delta-nan` | as `refuse-bc-delta-negative`, field 2 `NaN` | `IGLOO: bc.txt 411/413 inlet: field 2 (delta) must be a finite number > 0` |
| `refuse-delta-nodrag` | own `INPUT/bc.txt`: every inlet recoded 411 with δ = 1e-3 m (`make_bc_refusals.py`); `drag = NoDrag` | `IGLOO: bc.txt 411/413 inlet: the speed over delta needs a drag law (drag = NoDrag)` — refused after the file is read, the count of 411/413 cells printed first |
| `refuse-bc-delta-no-g` | own `INPUT/bc.txt`: every inlet recoded 411 with δ = 1e-3 m and its 10th field G dropped (`make_bc_refusals.py`) | `IGLOO: bc.txt 411 line without G (an ATLAS before the mixture rule): regenerate it` — a 411 line is a 401 line: the same check, the record's own code in the message and the stop |
| `refuse-bc-delta-krho-negative` | own `INPUT/bc.txt`: every inlet recoded 411 with δ = 1e-3 m and field 1, krho/(1 − krho_tot), negated (`make_bc_refusals.py`) | `IGLOO: bc.txt 411 inlet: krho/(1 - krho_tot) and G must be finite and >= 0` — the cell and its smallest values printed first, as for a 401 |
| `stop-delta-march-nonfinite` (run-time stop, `igloo_injection_stop_case`: `check_refusal.py --at-injection`, the exit and payload of a refusal, "Placing particles" in the log, no "Stop condition") | own `INPUT/solfile.tec` and `INPUT/bc.txt`: the 2×2×2 box of `refuse-gas-no-density` (gas 10 m/s along x) with the gas viscosity `MIL` 0 in every cell and its four inlet records coded 411, δ = 1e-3 m (`python3 make_gas_refusals.py`); drag-stokes's `phase.txt` and `properties.dat` symlinked; Stokes drag, one thread | `IGLOO: the speed ratio over delta is not finite: inlet 411 of block 1 face 1 cell (1,1), family 1, parcel diameter  1.18900E-05 m, delta  1.00000E-03 m, gas speed  1.00000E+01 m/s` — stopped at the first parcel's injection (the scatter pre-pass), the gas density, viscosity, temperature, γ and the particle density printed first: Re = ρ_g w d/μ_g is not finite, nor Stokes's relaxation time |
| `refuse-gas-no-density` | own `INPUT/solfile.tec`: a 2×2×2 box (`tools/make_box_case.py --nx 2 --ny 2 --nz 2`) whose density variable `"Roi( 1 )"` is renamed `"Q( 1 )"` (`python3 make_gas_refusals.py`, run from this directory); drag-stokes's `phase.txt`, `properties.dat` and `bc.txt` symlinked (the stop comes before the boundary file is read) | `IGLOO: the gas file has no density variable (Roi(s) or rho(s))` — refused at the gas import (`allocation.f90` `import_gas`), the block named first |
| `refuse-vapour-cc` | mhb98-water-psat's case (`bc.txt`/`phase.txt`/`solfile.tec` symlinked to mhb98-water's), its ATLAS water table with the `Lv` column divided by 1000 (kJ/kg written as J/kg; every other byte unchanged), no `Lv`/`Mv`/`cpv` keys | `Lv column: not the slope of the Psat column` |
| `refuse-vapour-ini-both` | `mhb98-water-psat`'s case, its table symlinked: `latent-heat` in `input.ini` beside the `Lv` column, which `Psat` goes with | `IGLOO: latent-heat given both in input.ini and as a properties.dat column` |

Every case stops at setup, with nothing injected or integrated. **`refuse-boiling-pressure-noevap` is RED** on a reader that checks the key only for an evaporating material: the run integrates to "Stop condition" with exit 0 and writes its output. **`refuse-boiling-pressure` is RED** on a reader that ignores the key: the run integrates to "Stop condition" with exit 0 and writes its output. **The two pure-2D cases are RED** on the solver without
their checks: the one-plane mesh runs on a block of zero cells in k and stops at the record count
(`IGLOO: bc.txt record count is neither one copy nor one copy per family`, 880 records against 800 faces), the
5-integer file at the legacy-schema stop (`bcdef = 1`, the first header's sixth value borrowed from the next
line) — neither is their payload. **The ten size-distribution cases are
RED** on a reader that splits the inlet line with a list-directed read: a path ends at its slash (`tables`,
`INPUT`), so nine of them stop at `unsupported distribution law` with exit 1 and no payload, and the
600-character line is cut to 512 characters and run as a Dirac (exit 0, output written). The six table
cases are also RED on a loader that resolves the file but refuses every table (`IGLOO: tabulated size
distribution not implemented`, not their payload). **The five chimera cases are RED** on a
reader without the 102 record, which stops each of them at the first chimera payload (`bad BC cell line`,
exit 1, not their payload), and on the reader with its five chimera checks taken out, which runs each of them
to "Stop condition" with exit 0 and writes its output. **`refuse-periodic-not-mutual` is RED** on the link
table of 101 records only, which never looks at the 201 faces: the run integrates to "Stop condition" with
exit 0 and writes its output. **The two gas-order-2 interface cases are RED** on the solver without the interface
pass, which never reads the orientation integers: both run to "Stop condition" with exit 0 and write their output.
**The two gas-order-2 periodic cases are RED** on the interface pass of 101 faces alone, which never reads a 201
record's orientation integers: both run to "Stop condition" with exit 0 and write their output.
**The three `properties.dat` cases are
RED** on a reader that takes three columns by position, which runs each of them to "All particles out of
domain" with exit 0 — the two-enthalpy header as an absolute datum with `hOff = 0`, the typed row with
its enthalpy undefined (ORION keeps only the last row's read status), and the decreasing `Psat` column
unread. **The four INI-contract
cases are RED** on a reader without their checks: `method=3` runs to
non-finite states with exit 0 and three output files; `gas-order = 3` silently runs as 2 (a warning that
cannot fire, the value being reassigned before the test); `out-file = nonsense` runs as both with a warning (and
the registry default `E+S` parses as `E`); `ode-solver = H-radau5` is a plain `stop`. **The five token cases are RED** too on selectors that print their menu and execute a plain `stop` (every model selector in `Lib_Drag`, `Lib_Heat`, `Lib_Breakup` and
`Lib_Evaporation`): exit 0, empty stderr, nothing a
harness or an embedding parent can tell from success; every one of those selector stops is an `error stop`
(eleven, each `'IGLOO: unknown …'`).
**`refuse-wedge-offcentre` is RED** too on a solver without the centring check: the fold band (`axisymFold`,
|θ| ≤ δ/2), the 2.5D gas sample (`sampleGas2D`) and the meridian-frame deposits (`toMeridian`) all take
`refDir` as the sector *centre* — the MOSE/ATLAS layout, k-planes at ∓δ/2, which the production nozzle
solution centres to exactly 0.0 — and on a [0, δ] sector such a solver runs the case to
"All particles out of domain" with exit 0, the gas and every deposit rotated by δ/2.
**The two `bc.txt` copy cases are RED** too, on a reader that consumes copy 1 only: `bc-copies` feeds
its three families copy 1's field 1, 0.34/(1 − 0.51), and runs to "All particles out of domain" with exit 0, 75
exits at ṁ = 8.32653e-4 kg/s each, and `bc-copy-order` runs like `two-fam-bc` fed copy 1 for both families (exit
0, seven output files, family B's 25 exits at 8.32653e-4 kg/s instead of 4.163265e-4). **The two 401-record cases
are RED** on a reader without their check: both run to "Stop condition" with exit 0 and 25 exits, `refuse-bc-no-g`
(G taken as 0 where it is missing) at ṁ = 0.34 · 1.2e-3 = 4.08e-4 kg/s per parcel, its `krho` read as
krho/(1 − krho_tot) (the regenerated file gives 0.34/0.66 · 1.2e-3 = 6.1818e-4: 34 % short), and
`refuse-krho-negative` at ṁ = −0.34/0.66 · 1.2e-3 = −6.18182e-4 kg/s. **`refuse-gas-no-density` is RED** on a gas import that ends on a bare `error stop 1`:
exit 1, not 128, and no payload in stderr (the stop code `1` alone).
**`refuse-bc-delta-no-g` and `refuse-bc-delta-krho-negative` are RED** on a reader that names every such record a 401: both stop with the 401 payload (`IGLOO: bc.txt 401 line without G ...`, `IGLOO: bc.txt 401 inlet: krho/(1 - krho_tot) ...`), not theirs.
**`stop-delta-march-nonfinite` is RED** on a solver without the stop (its test `kV < 0` never true): the parcels leave at −U and the run ends on "All particles out of domain", exit 0, no payload, a "Stop condition" line.
**The two cut-overlap code cases and the thirty-seven refusals of the cut are RED** on a reader without the cut, which stops at the first 105/106 record with `IGLOO: boundary code 105/106 (cut-overlap) is not supported by this version`: the thirty-eight whose bc file holds such a record end there (exit 128, not their payload), and `refuse-cut-stray` (its records written 400) runs to the end with exit 0. The six controls (`refuse-cut-box-cross`, `-shift`, `-end`, `-end3`, `-donor-face`, `-partner-vol-in`) stop with that same text on such a reader: they gate a reader that refuses a valid cut mesh, not one without the cut. On a reader without the pair checks and the empty-layer check, `refuse-cut-pairs-empty`, `-retired-donor-cut`, `-donor105-empty`, `-donor105-nopair`, `-donor106-nopair` and `-facelet106-nopair` are accepted (that same stop); on a volume tolerance of 1e-10, `refuse-cut-partner-vol-in` is refused. The texts carry the line, cell and value the check read; `make_cut.py` (run from this directory, a second run rewrites its output byte for byte) writes every case from `tools/make_cut_case.py`.

**`refuse-plane-x` is RED** on a solver that
does not read `plane-x` (nor checks the keys of `[IGLOO-IO]`): it runs to "Stop condition" with exit 0, no
payload, and writes three `.dat` files. **`refuse-plane-x-empty` is RED** on a reader that skips a `plane-x` of no
value: it runs to "Stop condition" with exit 0 and writes three `.dat` files and no planes file.

**The cases of the sections** hold one way each in which `input.ini` would lose a key: a key out of its section
(`section-q-comb`, `breakup-section-key`, `section-key`), a section given twice, a section that is not read
(`section-old`, `properties-section`). The log names the section each key goes to.

**The cases of the constants** hold one rule each: a constant a model needs and neither `input.ini` nor the line
gives, a value out of its range or not a finite number, a key that is no constant, and a model where a constant
belongs. `test_material_constants` holds the values that are accepted.

**Not here.** The mixed-Nk refusal (`allocation.f90`, `IGLOO: mixed 2D/3D blocks are not supported`)
needs a two-zone `solfile.tec`; it is verified on a scratch fixture only and has no case.
`ode-solver = H-dopri5` is accepted: `standard/drag-stokes-dopri5` gates it.

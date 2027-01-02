# Changelog

All notable changes to IGLOO are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [2.6.0] - 2027-01-02

### Changed

- The population file `write_population` writes is always version 4 and ends with a record section (bit 4 of its
  sections word, magic `IGLOOREC`): per material the length in bytes of the exit record and of the release record at
  the save (−1: no record of the run yet; −2: unknown) and a CRC-64 of their last 4096 bytes up to that length. A
  file without sites and with every ID below 2147483648 also carries version 4's 64-bit IDs and birth records; its
  sections word is 4, 5 (with sites), 6 (with the wall window) or 7. IGLOO 2.5 and older do not read such a file. A
  save records a record the run has opened as its file stands (with `[IGLOO-IO] atomic-output = true` forced to the
  disk first; one whose end is not a row's end, or that cannot be read or synced, recorded unknown with one warning,
  so that a continuation appends to it as it stands: a record never fails a save), and every other record, a record
  the run does not write included, as the population file it continued from gave it, no file looked at.
- `write_population` between `Shared_Step_Begin` and `Shared_Step_End` stops the run, as `writeout` there does.

### Fixed

- A time-accurate run continued from a binary population file appended to its exit record (`outloc-<mat>`) and its
  release record (`injection-<mat>`) without looking at the rows already there, so the rows the run before it wrote
  after its save were in them twice. At its first step, before it writes anything, the continuation now settles
  every record it writes against the lengths the population file recorded: one that is longer is cut back to its
  length in place (POSIX `truncate`; one notice with the rows and bytes dropped), on one rank and in block mode, text
  and binary, then appended to; one the save did not hold is begun anew (a file there replaced, with one notice); a
  record shorter than its length, one whose length does not end a row or whose last bytes are not those checked at
  the save, one it cannot read, or one to cut or to widen it cannot open for writing stops the run before any file is
  changed, naming the file to move aside under a name not yet used. A record whose length is unknown, and every
  record of a population file of IGLOO 2.5 or older, is appended to as it stands, with one warning per record file. A
  record a continuation does not write (`out-injection = off`, no sites) keeps at its saves what the population file
  it read recorded, so a later continuation that writes it again cuts and appends to the earlier run's file.
- A time-accurate step whose rows of the exit or the release record could not be written (a full disk, a quota) left
  the part it wrote in the file, and the later steps appended behind it: a binary record was off its row grid for
  good, a text record kept a row glued to the next. The step's rows of that record are now dropped whole (each record
  stands alone): a record the step appended to is cut back in place to the bytes it held before the step, a file the
  step began is removed so that the next step that writes the record begins it (a symbolic link to a file is kept and
  its target cut to zero bytes, a pipe or a device kept as it is; a file whose removal is refused is emptied), each
  with one warning, on one rank and in block mode (the root cuts, removes or empties the merged file, every rank takes
  the outcome). An append whose open fails, or a rank's part that fails, reaches no byte of the record: nothing is
  cut. A cut-back that fails (a record that is a device) is one more warning, and every later save records that
  record's length as unknown. A record a step appends to is opened for writing only, so that one that cannot be
  written fails its open alike under every compiler, with nothing to cut back. A save's reason for a record whose end
  is not a row's end reads `its end is not a row's end` (it was `its last row is cut short`, also for a header cut
  short).

## [2.5.0] - 2026-12-28

### Added

- `[IGLOO-IO] atomic-output` (`true`, `nosync`, `false`; default `true`): every whole output file, the grid files
  (`source`, `euler<fam>`, `wall`), the particle files of a sweep and the snapshots of a time-accurate run, is written
  under a temporary name `<name>.part.<ext>`, forced to the disk and renamed over its name, so that a reader, a copy,
  a killed run or a full disk meet the previous complete file or the new one, never one in part; `nosync` skips the
  sync, `false` writes in place as before. Under MPI the ranks' shards are renamed without the sync, the merged file
  in the key's mode. A coupler sets the default before `setup` (`IGLOO_variables` `IGLOO_atomic_default`); the key
  takes precedence. The temporary files a killed run left are removed at the start of a run and at its normal end
  (`clean_outputs`). Needs ORION's `Lib_AtomicFile`. Each file's size on the disk after its close is compared with the
  size written: a run-time library may lose the failure of the last write of its buffer (gfortran at a full disk or a
  file-size limit), and a file left shorter is a failure (status 9001; 2 for a grid file), never renamed over the
  previous one; a grid file the stream writer could not write is not written again by ORION's writer. A file written
  by ORION's writer (the wall file, `szplt`, the grid files under `IGLOO_TEC_FAST=0` or that the stream writer
  declines) has the check from the first ORION release after 2.3.0.

### Changed

- A file that cannot be opened, written or closed (a full disk, a quota, a permission) is a warning,
  `[WARNING] <file> was not written (status N)`, and the run goes on with the previous file left as it was: before,
  the particle files, the snapshots, the rank merge and the population file stopped the run (or failed it in the
  run-time library), and the grid files written by ORION's writer went on silently. `write_population` and
  `writePopulation` take an optional `status` (a failure then leaves no file at the path and no warning: the caller
  decides). Under MPI, one rank's failed shard leaves no shard and the merged file of the previous sweep; a failed
  merge leaves the shards. In a time-accurate run under an owner map (block mode) the same holds for the merged
  snapshots and for the exit and release records at the step that begins them (the later steps append in place); a
  rank's part of a step that fails drops the step's rows of every rank with the root's warning; `write_population`
  returns the root's status on every rank. A record a time-accurate run could not begin at its first step (one rank:
  the open; block mode: a part, the merge or its renaming) is begun again at the next step that writes it, never
  appended to the previous run's file.
- IGLOO requires ORION 2.3 (2.3.0 or a later 2.x: `Lib_AtomicFile` and the `mode` argument of its Tecplot
  writer). A `deps.lock` that holds an ORION 2.2 release no longer satisfies the requirement: the configure selects
  the newest 2.x release again; a checkout given with `--include-orion` is checked against it.

## [2.4.0] - 2026-12-28

### Added

- Block mode under MPI: a parent that partitions the mesh by blocks passes its map (`set_block_owner`); each rank
  integrates the parcels of its blocks and hands a parcel to the rank of the block it enters (`IGLOO_Mod_Packet`,
  `IGLOO_Mod_Handover`). The time-accurate step interface runs under ranks with a map; `next_step`,
  `relaxation_time` and `parcel_totals` return the value over every rank. The parent writes the gas of its own
  blocks only: at gas order 2 the value of a ghost node read from another rank's block is computed on that rank and
  exchanged at each fill: no partition is refused for its ghost nodes (a face met by blocks of several ranks, a
  corner of three or four blocks); chimera (102) and 103 connections between ranks stay refused. An offer or a
  removal is posted on the rank that owns its block: `add_absorption_rate` and `add_removal_rate`, as
  `add_birth_rate`, refuse a block another rank owns.
- A steady sweep under block mode stops a parcel at the rank face it reaches and the next sweep continues it on the
  rank of the block it enters: once the gas, the births, the offers, the removals and the switch of the Eulerian
  moments hold, the sources and particle files are the one-rank ones from sweep K + 1 on, K the most rank faces one
  trajectory crosses; a material that absorbs from an offer or loses mass to a removal meets them at its converged
  state only. With steady sweeps root's hand-over line, `[IGLOO] block mode: parcels handed over <h> (stages <a>,
  events <b>, sweeps <c>), the most of one parcel <m>`, gives K as m: the largest hand-over count of any parcel a
  steady sweep handed since set-up (the time-0 hand-over counted, a child or a residue starting from its parent's);
  with m as the line stands after the sweep judged (0 before any hand-over), at least m + 1 sweeps since the last
  change of what a sweep integrates is a safe test of the one-rank result (late at times, never early; a material
  that absorbs from an offer or loses mass to a removal meets it at its converged state only). A time-accurate run's
  line has no such count. Each rank's piece of a trajectory is a zone of its own (`segment
  <s>` in its title). Block mode stops every rank on a material with more than 1023 groups and on a parcel that
  crosses more than 1023 rank faces.
- Injection in a time-accurate run under block mode: a site is evaluated and releases on the rank of its face cell's
  block; `injected_totals` returns the totals over every rank, the same on every rank; the release record is written
  as one file; a population file written on some ranks is read on any number of ranks.

### Changed

- A released parcel's ID is its site's: the k-th release (from 0) of site s of a group with S sites takes the ID
  base + s + S k, base the group's largest ID when its sites started (0, or the largest ID of the population file
  read). It no longer depends on what the other sites released in the same step, so a site's IDs, random streams and
  drawn diameters are the same at every rank count; with sites that release at different steps the IDs of 2.3.0 move.
  A site that has released 2147483647 parcels (its count's largest value) stops the run.
- The population file of a run with injection sites (or with an ID above 2147483647) is version 4: 64-bit IDs and
  ID counters, a word that says which sections follow, and each group's ID base. Versions 1 to 3 are still read; a
  version-3 file continues its sites' counts and numbers the next releases above its largest ID. The offer that would
  number a release past the largest 64-bit ID stops the run. A version-4 file is refused when a group's ID base is
  negative, above its largest ID, or would give again the ID of a parcel the file holds, and when its sections word
  holds a bit other than the sites' and the wall window's; its sites, released totals and ID bases are set only when
  the file is read whole. A file of any version is refused when a group's largest ID is negative or a parcel in
  flight holds an ID above it. IGLOO 2.3.0 refuses a version-4 file (by its version).

- A breakup child's ID is computed from its parent's ID and its position on the parent's shed list, the same at
  every rank count, so the children's IDs differ from 2.3.0's; the parcel IDs are 64-bit. The binary particle files
  hold every ID exactly. A family that sheds breakup children takes at most 9 214 148 pinned parcels (its fourth
  generation's IDs stay within 64 bits); more are refused at set-up.
- The ID columns of the text particle files are 20 characters wide (2 × 20 for the plane file's ID and parent), which
  hold every ID, in a time-accurate run and, in a steady sweep, for a material that sheds breakup children or whose
  largest possible ID (its pinned parcels, residues and births) is above 9 999 999; every other material keeps 8
  characters (10 for the plane file's), as in 2.3.0. A time-accurate run's exit, release and snapshot files therefore
  differ from 2.3.0's in that column. A run continued from 2.3.0's files appends to them: a text file goes on at 20
  characters after its rows at 8, a binary file keeps its rows and its header takes the ID width `I20` (IGLOO 2.3 then
  no longer continues it).
- A breakup child's scatter markers take their phase from a 64-bit hash of its ID (every other parcel keeps the
  golden-ratio phase of its ID), so the children's markers differ from 2.3.0's.
- `[IGLOO-Parameters] probe-ids` takes 64-bit IDs, in tokens of up to 40 characters (a range of two 19-digit IDs); a
  list of more than 2147483647 IDs is refused.
- The per-pass child counts are printed after the breakup passes.

### Removed

- The cross-rank census of the breakup children (one collective per breakup pass).

### Fixed

- In the text particle files of a time-accurate run, and of a steady sweep whose material sheds no breakup children
  but can write an ID above 9 999 999, an ID of 8 digits filled its 8-character column and was printed against the
  field before it (`0.113000E-1010000000`), so a reader that splits a row on blanks got one field too few, and an
  ID above 99 999 999 printed as asterisks (in the plane file's 10-character columns: against the field before it
  from 1 000 000 000, as asterisks from 10 000 000 000). Those ID columns are now 20 characters wide.
- The Eulerian field of a parcel at rest: a segment whose path was below 10⁻²⁰ m deposited nothing, so a drop that
  rests while it evaporates was missing from the field's count and mass for the time it rested. Such a segment now
  deposits its count and mass by its residence time, and its velocity and temperature at the weighted mean of its
  start state and its end state before the jumps at the segment's end (a phase change, a breakup event, a coupler's
  exchange); a segment that holds no mass adds no velocity or temperature. A segment with a path deposits as before.
- At gas order 2 a block one cell thick along x or y read, in the fill of its ghost ring, ghost values the fill had
  not written (the second cell from a face lay across the block, and the edge ghosts of a block one cell thick along
  y read the ghost across it): its results depended on what that memory held. The ring now takes the block's one
  cell (2 c - c = c); blocks of two cells or more read what they read before.
- A group number past 999 is written whole in the zone titles of the particle files; it was written `***`, and the
  parcels of every such group shared one title. The titles of the groups up to 999 are unchanged.
- `add_birth_rate` in a time-accurate run queued the birth and returned: only the steady sweep takes the births, so
  no parcel was ever born. The call stops (`IGLOO: add_birth_rate: [IGLOO-Numerics] time-accurate = true takes no
  birth`).
- A steady run that pins parcels at its faces, on a boundary file with a code that carries no inlet payload (404-410,
  412, 414-420, 501, 502), crashed at set-up: the pinning read inlet columns those cells do not have. The set-up
  stops, the code, block and face named (`IGLOO: a steady run injects through codes 401-403, 411 and 413 only: ...`).
- The stage lookup of a time-accurate step past a symmetry plane, off an axisymmetric wedge, went on from the centre
  of the plane's face cell, not from its crossing: past the plane the ray towards the mirrored stage state could meet
  another face than the stage's path does, and take its gas in another cell or at another crossing point. It goes on
  from the crossing, as on a wedge.
- A time-accurate step whose chord met an exit after three symmetry-plane mirrors ended the parcel lost: bc 0 in the
  exit record, counted in the step's warning, no wall impact booked. The exit is now recorded as that exit: its code,
  crossing point, angle and face area in the exit record, the wall's eroded and impact mass booked; the exit file counts
  the parcel under its outlet's code and the step's warning no longer counts it lost. Off an axisymmetric wedge the walk
  now goes on after the third mirror too, so a parcel whose chord then ends in a cell (past a periodic face) is kept,
  where it was lost. A fourth mirror still ends the parcel with bc 0; off a wedge its exit record now holds the position
  after that mirror, not after the third.
- A time-accurate step whose chord, after a mirror whose image no cell held (an exit or another plane met in the same
  step), had to go on from a point past a symmetry plane (on the side the chord moves to) went on from the centre of the
  plane's face cell: the exit it then met was recorded at a point off the folded trajectory's crossing, and the wall's
  impact booked there, with no warning. Such a point is a start computed on a plane not normal to an axis (past it by
  its rounding), a start past the plane within the containment band in which its cell holds a point, the restart 1e-12 m
  inside the first of two planes that meet at less than a right angle (it lies past the second), and the restart 1e-12 m
  inside a plane that the walk meets again at once (a chord aimed at the line where the plane meets an exit face). On
  cells with plane faces the chord now goes on from that point when it lies past the plane by at most the larger of the
  cell's containment band and that 1e-12 m.
- A time-accurate run that reads a population file after a step in which a parcel left (a host that continues the run
  in the same process) put a read parcel into that parcel's slot without clearing its exit angle and face area: when
  the read parcel was later lost (bc 0), its exit record carried them. A read parcel now starts without them.

## [2.3.0] - 2026-12-24

### Added

- A time-accurate run on an axisymmetric wedge mesh. The step's chord and a stage's lookup ray are followed through
  the faces in order: at a k-plane the rest of the chord turns by one sector, at a wall off the axis plane the image
  is taken at the facet met, an exit records the crossing the walk meets (point, angle, the velocity and the cell the
  erosion takes); between two mirrors at most ceil(pi / wedge angle) + 1 k-planes; after three mirrors the k-planes
  left are walked; a lookup goes on in the partner cell past a connection or a periodic face. The stage's rates are
  turned back to the parcel's azimuth; the stage's source and `parcel_totals`' momentum are in the meridian plane
  (axial, radial, azimuthal); the offer turns the cell's gas velocity to the parcel's azimuth. A text population
  parcel outside the sector is turned into it at the read (one notice per file); a binary slot outside it is refused.

### Fixed

- A `200` face of a mesh that is not an axisymmetric wedge whose normal points along the azimuth about the x axis
  (the side face of a box whose cells lie off the axis) was taken for a sector plane; it reflects.
- A time-accurate step that passes a periodic face (`201`) and then a symmetry plane whose mirror image lies past
  another boundary face started its next round from the chord's crossing of the plane on the other side of the
  periodic pair, outside the domain: an exit through that face was recorded at the mirror image, past the face, in
  another face cell. The round takes the chord as the walk transported it, on the partner's side.

## [2.2.0] - 2026-12-22

### Added

- Injection at the inlet faces in a time-accurate run: `[IGLOO-BC] parcels-per-cell` N (an integer from 0 to
  999999999, required when the boundary file holds inlet cells, 0 = no injection). At set-up the inlet faces are
  pinned as in a steady run and each boundary face cell and group becomes a site; at the start of a step a site
  releases one parcel when it holds at most N of its own parcels in its injection cell and the cell's residence time
  over N + 1 has passed since its last release, the parcel carrying the mass the face brought in since then, at the
  site's points in turn, its diameter drawn from its own random stream. The release enters the offer of its step
  (`next_step`). New: `injected_totals` (what the sites released and hold), the release record
  `injection-<mat>.dat|.bin`, population file version 3 (birth records, site state, released totals), the stream
  forms of the four size laws. A site of the Dirac law whose radius is not positive is refused at set-up, and the
  offer that would number a release past the largest 32-bit parcel ID stops the run.
- A version-3 population file with a site's pending mass, last release or release count out of range, or a released
  total that is not finite, is refused; a refused file sets none of the sites' state and released totals.

## [2.1.2] - 2026-12-20

### Changed

- At gas order 2 a database stream without a velocity (none of `up`, `vp`, `wp`) or without `temp0` takes the gas
  velocity and temperature interpolated at its injection point, as the integration samples the gas, in place of the
  values at the first node of its dual cell: its injection state moves by up to the gas's variation across one dual
  cell.

### Fixed

- A segment whose ray along the velocity met no face of a hexahedral cell (a parcel on the face it leaves through,
  or grazing out of it: streams injected on a node plane, children born on the outlet plane) took the ray's miss
  value as its distance to the exit face, 1 m or the distance back to the plane of the last face tried, whatever the
  cell's size. It now takes the cell's span, the largest distance between two of its vertices, computed on a miss
  only; a hit keeps its distance. Such a parcel leaves on its first step either way; the refinement onto the face
  starts from the shorter time.
- A parcel the drag stops in a gas at rest ran its last segments to 20 times the distance to the cell's exit face
  over its speed, a speed about to vanish: a 20 µm stream that stops 0.07 s after its start, crossing a face just
  before its stop, ended up to 142 s later (in 3-D a ray that meets no face made it 1 m over the speed). Where every
  gas value of the cell is within the rest speed (10⁻⁸ m/s) and no body force acts, a segment now ends one
  relaxation time after the time the drag, at its segment-start relaxation time, takes to bring the speed to the
  rest speed. Under Stokes drag that is the stop plus one relaxation time, and the exit time adds the stuck ending's
  rest segments; a law whose relaxation time grows as the parcel slows closes on the stop over a few segments. A
  moving gas or a body force leaves the segments as they were.
- An offer `next_step` makes inside a step (after a stage) rated every parcel on the gas of its step-start cell and
  summed its rates there, while its stage state may lie faces away: the offer was too long where the gas at the stage
  state relaxes the parcel faster and too short where it relaxes it slower (by 27 % and 13 %, four and two cells away,
  on a viscosity that grows by 6.7 % per cell). Each parcel is now rated in the cell its stage state lies in, as the
  next stage locates it, and loads that cell (at gas order 2 the dual cell the next stage takes there). The offer
  between steps is unchanged. `relaxation_time` called inside a step read the step-start cell too and now takes the
  stage state's cell in the same way.
- The point-in-cell test of a hexahedron had two arithmetics, one with the planes computed in place and one with the
  planes cached at cell entry: an optimiser that fuses the operations differently in the two (ifx 2024.1 at -O3)
  could put a point within half a unit in the last place of the containment tolerance inside one and outside the
  other. Both now use the cached planes' arithmetic, and so do the distance that ranks the candidates of a search no
  cell accepts and the choice of the face a point lies beyond.

- A time-accurate parcel that crossed a symmetry plane and then a wall in the same step recorded the impact on the
  step's chord from the boundary cell's centre with its unmirrored start velocity: the normal component of the
  impact velocity crossing the plane, the impact angle, the erosion and the impact position were wrong, and in a
  corner of two planes the wall could be met before the second plane. The chord now goes on from the plane
  mirrored: the impact is the crossing of the folded trajectory, its velocity interpolated as on any chord.
- A time-accurate parcel whose step crossed a face between two cells and then left the domain (a wall, an outlet, a
  connection followed by a wall, a periodic face, a plane) ended with bc 0 and the warning `parcel(s) whose end
  position no cell holds`, booking no impact: the end-of-step walk kept the chord's start at the step's start and,
  past the first face between two cells, stepped back. On `erosion/wall-flux`'s deck, 3000 parcels at 40 m/s, 4.1 %,
  11.8 % and 37.8 % of the exits at 0.1, 0.3 and 1 cell of displacement per step, each the share of last chords that
  leave the domain from another cell than their own. A parcel past a periodic face whose image lay beyond a wall was
  kept in flight outside the domain. The chord now goes on from each crossing, with the velocity and the time
  interpolated there.
- A stage state two or more faces from the step-start cell read the gas of the wrong cell and put its force there:
  the lookup walked back and forth between the start cell and its neighbour and kept the one its step count's parity
  gave (at gas order 2, the dual cell nearest to it). The force a parent receives from `gas_rate` after each stage
  went to that cell. The lookup now goes on past each face between two cells to the cell that holds the state.
- At gas order 2 a parcel on a face, an edge or a node of the gas dual cells (a parcel started at a cell centre, or one
  moving along such a face) was given a dual cell by the last bits of its position, which differ between compilers
  and optimisation levels: its deposit could land on either side and a crossing could be written at its injection.
  It now takes a cell its velocity points into (a component across a face counts above the containment tolerance
  over the cell's diagonal, of the speed), then, where its velocity has no component across the face, one the gas
  velocity at its point points into, then the one whose centre is closer, then the one of lowest index, wherever it
  is placed (injection, crossing, a child's or a residue's birth, each stage of a time-accurate step); in 2D a parcel
  within the containment tolerance of a dual cell's edge stays in that cell, as in 3D.
- At gas order 2 in 2D a parcel moving along the edge of a dual cell that held it only within the containment
  tolerance had no residence estimate in that cell (its ray meets no edge): its steps fell to 1e-8 m and it was given
  up ("stuck in cell"). The step now takes the residence in that dual cell from the point moved inside the
  tolerance, as for a parcel inside it.

## [2.1.1] - 2026-12-16

### Fixed

- The step `next_step` offers under the drag laws that depend on the Mach number (Carlson-Hoglund, Henderson, Crowe,
  Hermsen) took the drag factor at Mach 0, short of the slope along the slip by up to 2.3 times: one step at the offer
  could miss the slip by up to 2.8 times the tolerance. The factor is read from a table in the Reynolds and slip Mach
  numbers, under Henderson in three tiers of Tp/Tg up to 1000; a slip Mach number above 10, or under Henderson a
  Tp/Tg above 1000, stops the offer.
- Henderson's drag law put the −1/S⁴ term of its supersonic branch (Mach 1.75 and above) outside the 1.86 √(Ma/Re)
  bracket, as the Shimada (2006) catalog prints it; Henderson (1976, eq. 2) has it inside. The drag coefficient was
  low by up to 27 % from continuum to slip flow (21.5 % below the continuum limit 0.9 + 0.34/Ma² at Mach 1.75, γ 1.4)
  and high by up to 9 % towards free-molecule flow, and the transonic bridge carried the error down to Mach 1 (up to
  25 %).

## [2.1.0] - 2026-12-16

### Added

- `set_output(write, tag)`: the parent chooses, sweep by sweep, whether a sweep writes its particle and grid files, and
  the tag of their names. A sweep that writes nothing computes the same sources, eulerian fields and wall sums.
- `[IGLOO-IO] particle-format = ascii | binary`: `binary` writes `<kind>-<mat>.bin`, a header then rows of one fixed
  size (integers int64, reals float64, little-endian); `scripts/igloo_particles.py` reads them and writes the text file.
- `[IGLOO-IO] field-format = ascii | szplt`: the grid files as Tecplot SZL through TecIO (a build with `USE_TECIO=ON`).
- `[IGLOO-Numerics] time-accurate = true`: the parcels persist and advance with a gas solver in physical time, one
  shared step at a time, stage by stage with the gas solver's Runge-Kutta rows (1, 2 or 3 stages); drag and heat.
  The step interface is `IGLOO_Mod_Step` (`next_step`, `give_step`, `Shared_Step_Begin`, `Shared_Step_Stage`,
  `Shared_Step_Events`, `Shared_Step_End`), described in the coupling page. A steady run is unchanged.
- `[IGLOO-Parameters] population`: the initial population of a time-accurate run, a text file or the binary file
  `write_population` writes; `read_population` replaces the population of a run that continues.
- `set_time`, `run_time`: the parcels carry the run's simulation time, given once by the parent before the first step.
- `[IGLOO-Numerics] step-tolerance`: the tolerance of the step `next_step` offers. The bound covers the coupled
  system of the parcels and the gas of a cell, at `gas-order = 2` on the dual cells, with the drag law's factor
  beyond Stokes.
- The outputs of a time-accurate run: at each `writeout` the source, a snapshot of the parcels in flight and, with
  `[IGLOO-Erosion]`, the wall file of the impacts since the previous one, under the tag of `set_output`; the exit
  records at each step, with the parcel's mass and the simulation time, in either particle format.
- `relaxation_time`, `parcel_totals`: the largest drag time and the mass, momentum and energy of the parcels in flight.
- `heat-transfer = Stokes`: Nu = 2, conduction only.

### Fixed

- With `print-dcell`, a segment that a refined retry ends inside a cell (since 2.0.0) wrote a trajectory row although it
  crossed no cell: after a breakup event, at a nucleation just before a face, after a reflection at gas order 1. The
  rows are again those the key documents: every `print-dcell`-th crossing (a periodic wrap is one), `time-end` and a
  boundary exit.
- With `print-dcell` of 2 or more at `gas-order = 1`, a periodic (201) wrap did not advance the crossing count: the wrap
  wrote a row when the count before it was a multiple of `print-dcell`, and the parcel's later rows fell one crossing
  off. A wrap is now one crossing at either gas order.
- At `gas-order = 2`, a parcel whose material absorbs or is removed from holds, absorbs and loses mass in the geometry
  cell it is in. That cell followed the parcel only near the block boundaries: a parcel booked its whole interior
  traverse in the cell it came from (`exchange-absorb` at gas order 2 took 41 % of the offer, 15 of 25 rows of cells
  nothing). Such a parcel now takes the geometry test at every step; those stops write no trajectory row, so its
  rows are the same whether an offer is posted or not.

## [2.0.1] - 2026-12-10

### Changed

- Docs: the Theoretical Guide is split into Physics and Numerics, one short page per topic; it is self-contained and
  names no other solver.
- `CITATION.cff` has a complete abstract and new keywords; `AUTHORS.md` names IGLOO, not MOSE.

### Fixed

- Docs: the V&V drag page lost every section after its first figure: the V&V figures are written without comments.

## [2.0.0] - 2026-12-04

### Added

- `injection-<mat>.dat`: the state of every injected parcel at injection (`[IGLOO-IO] out-injection`, on by default).
- `[IGLOO-IO] traj-variables = mech thermo adim`: the column groups of the trajectory, scatter and snapshot rows, as
  `wall-variables` does for MOSE's wall file: `U V W`; `T`; the Stokes, Reynolds and Mach numbers, `Nu` with `thermo`, `We` and `Oh` for a
  material that breaks up (`stokes-length` gives the Stokes number its length). Default `mech thermo`: today's rows.
- `set_gas_fraction`: a coupler gives each material how to read its vapour, or its oxidiser, from the gas's species.

### Changed

- **Breaking.** `wall.tec` holds `g-<mat>` of every material, then the new eroded mass flux `g-ero` and `rdot`: no
  non-dimensional column (it held `er`, `g`, `rdot`).
- **Breaking.** `vapour-mass-fraction` and `X-eff` were removed: the gas gives them; IGLOO alone takes a dry gas, X = 1.
- Evaporation measures mass fractions against the gas without its vapour: none into a saturated gas.
- **Breaking.** The sections are renamed: `[IGLOO-General]`, `[IGLOO-ODE]` and `[IGLOO-Models]` become
  `[IGLOO-Parameters]`, `[IGLOO-IO]`, `[IGLOO-Numerics]` and `[IGLOO-Physics]`.
- **Breaking.** So have the keys: `heat` becomes `heat-transfer`, `interface` `evaporation-interface`, `blowing`
  `evaporation-blowing` and `timing` `timers`.
- **Breaking.** An unknown key in an `[IGLOO-*]` section stops the run, as does a section given twice or not read; the
  log names each key's place.
- **Breaking.** The constants of the materials come from `input.ini` (`[IGLOO-Phase]`, `[IGLOO-Evaporation]`,
  `[IGLOO-Combustion]`, `[IGLOO-Solidification]`, `[IGLOO-Breakup]`) or their phase-file line; `input.ini` wins.
- **Breaking.** The models are chosen in `[IGLOO-Physics]` alone, one word for all the materials or one each, with the
  new keys `carry` and `solidification`. A model on a phase-file line stops the run.
- **Breaking.** `models.txt` and `[IGLOO-Properties]` stop the run; the log gives the new name of each key of the latter.
- **Breaking.** No hidden defaults: `alpha-e`, `T-melt`, `T-burn` and the Beckstead constants must be given where a
  model needs them. `mu` is now `mu-liq`, one liquid viscosity for breakup and `P2T`.
- A constant of `input.ini` for a liquid property, the vapour's cp or the emissivity replaces its `properties.dat`
  column, with a warning. An unknown key in a section of constants stops the run.
- Docs: the user guide is reorganised: Prepare a Case, Configure, Run, Advanced Setup, Reference. The registry page is
  now `docs/user/reference/registry.md`.

### Fixed

- With ifx, a stop message built at run time came out as garbage: it is now written whole.
- Phase file: a group count that is not an integer stops the setup with ifx too (ifx read "18.015" as 18).
- A parcel that the drag stops short of a cell face ends its segment inside the cell; the solver no longer fails on it.
- A parcel that never leaves the domain stops the run with the reason once its records pass 1 GiB (it crashed).

## [1.3.0] - 2026-12-03

### Changed

- Injection: a 401 or 411 parcel starts from the gas velocity of the inlet FACE, `obj_bc_cell%uGasFace`, in place of
  that of its injection cell: kV times it (401), the speed ratio over δ times it with U its magnitude (411), along it
  for the `normal` direction token, its magnitude along explicit angles. A coupler sets it every sweep (hydra-MI2:
  the face state of MOSE's inflow flux); standalone it is the face value of the least-squares extrapolation that
  gives `mdotGas`. The 402, 403 and 413 inlets keep the gas velocity of the injection cell; the particle mass flow is
  unchanged. The run log's line of 411/413 parcels given the speed ratio 1 now names the reference gas speed
  (411: of the face, 413: of the injection cell).

## [1.2.0] - 2026-11-30

### Added

- Injection: the boundary codes 411 and 413, a 401 and a 403 whose payload field 2 is an injection length δ [m] in
  place of kV. Each parcel starts at the speed ratio a particle of its own diameter, released at rest, reaches over δ
  in the gas of its injection cell under the run's drag law (`Lib_Drag::injectionSpeedRatio`); every other field,
  the mass flow and the direction are the 401's and the 403's. A field 2 that is not a finite number above 0, or a
  411/413 inlet under `drag = NoDrag`, stops the setup; the setup log counts the 411/413 cells. A cell whose gas speed
  is 0 or not finite gives the ratio 1 without a march (the run log counts those parcels per sweep); a ratio that is
  not finite at a finite gas speed above 0 stops the run, naming the inlet cell, the family and the parcel diameter.
  See docs/user/boundary-conditions.md.

## [1.1.2] - 2026-11-26

### Changed

- Models: the pieces every right-hand side shares (parcel temperature, material properties, gas sampling at gas
  order 2, relative flow, drag and heat with radiation, motion rates, Euler moments, body-force accumulators, the
  penalty of a non-finite slot) are subroutines of `Lib_RHS.f90` called by each right-hand side; the results are the
  same to the byte.

### Fixed

- Models: every right-hand side returns the finite penalty 1e30 in every slot for a trial state at or below absolute
  zero, before any law is evaluated, and `rhsStandard` returns it for a non-finite slot as every model does: the
  solver rejects the step. Henderson's drag holds sqrt(Tp/Tg), a NaN at Tp < 0; under laws without a root of Tp
  the state was integrated as a valid one.

## [1.1.1] - 2026-11-26

### Changed

- Build: OSLO 1.1.1 or a later 1.x is required (was 1.1): its H-sdirk4 perturbs the Jacobian by the rounding unit of
  double precision and rejects a step whose right-hand side has no value.

### Fixed

- Geometry: a cell's volume is the integral of det J of the trilinear map of its nodes, the volume its bilinear faces
  bound, as MOSE and ICE compute it; it was a sum of five tetrahedra, exact only on plane faces, whose volumes did not
  tile a mesh with twisted faces (a 6×6×6 block with its inner nodes moved by up to 5 % of a cell summed to
  1 + 3.7e-5 of its box, a cell 3.9e-2 off). A cell's eight octants (gas order 2) add up to its volume, and the
  chimera overlap's 24 tetrahedra enclose the same volume. Plane-faced meshes change by round-off.
- Sampling: the inverse of the gas map takes one Newton step from a converged point. A sample kept its seed's offset,
  up to the Newton stop, so the right-hand side jumped with the position by about the solver's tolerance for a small
  parcel near a wall, and the solver ran out of steps.

## [1.1.0] - 2026-11-25

### Added

- Coupling: `IGLOO_Mod_Exchange` (`src/lib/coupling/`), the one module a parent code needs to exchange with IGLOO:
  `exchange_rate` and `gas_rate` (what the parcels give the gas, deposit and absorb), `track_processed` (the state the
  processed mass leaves at), `add_absorption_rate` and `absorption_packet` (mass offered to the parcels, from the gas
  or any other phase), `add_birth_rate` (new parcels of a 0-group line), `clear_import_rates`, `material_id`. A
  refusal comes back in plain words. See docs/development/coupling.md.
- Coupling: `add_removal_rate` takes mass off the parcels of a material in a cell, for the gas or any other phase:
  whole droplets leave at their own state, in proportion to the mass the parcels held there in the last sweep, and
  `exchange_rate` reports what left (`removed`). Every model can lose droplets this way.
- Combustion: `d-gen` in a burning material's `combustion` row, the diameter a coupler gives the drops of the mass
  the material generates in another phase (`gen_diameter`); IGLOO only holds it.
- Coupling: the parcels of a material absorb the mass offered in a cell in proportion to the mass they held there in
  the last sweep, mixing its momentum and energy; what they absorbed is reported per cell, apart from the smoothed
  source fields.
- `[IGLOO-General]`: `max-reflections` (default 10000) drops a parcel after that many reflections; `graze-standoff`
  and `corner-clear` set where a parcel stands after a grazing impact on a symmetry face (300). All three are read
  again at every sweep.

### Changed

- Combustion: the `combustion` row of a burning material in the models file must write `q-comb`, the heat of
  reaction per kg burnt (`q-comb=0` is allowed); a row without it stops the run.
- Combustion: `combustion=direct` without `T-burn` in its row takes `[IGLOO-Properties] boiling-temperature` as its
  burning temperature only when that is given at one atmosphere; with another `boiling-pressure` the run stops and
  asks for `T-burn`.
- Combustion: a value of the models file is one finite real number; `NaN`, `Inf` and a value holding `,` or `/`
  stop the run.
- Combustion: the oxide cap is a generic **carried material**: the line word `carry=constant|Gallier21` and the row
  `<material> carry <law> share= yield= carried= carried-0= residue= d-residue=` replace `cap=`, `xi-cap`, `xi-ox0`
  and `product`. The yield (kg formed per kg burnt, 1.889441 for aluminium and alumina) is an input, no longer built
  in; a carrying material without it stops the run. A `carry=<law>` word needs its `carry` row.
- A line of the phase file with 0 groups holds born parcels only (burnout residues, a coupler's births) and always has
  one family, named by `carried=` or not.
- Combustion: `q-comb`, `d-stop`, `d-burnout` and `d-gen` given in `[IGLOO-Models]` stop the run by name; they are constants of
  the material's row in the models file.
- Breakup: the constants of a material's breakup model are its row of the models file,
  `<material> breakup <model> key=value ...`, plain keys (`Comega`, `B1`, ...), each optional (absent: the published
  default; `WeCrit` as written, stored doubled). The 20 `[IGLOO-Models]` constants (`Cd` ... `WeTrans`) and the 23
  `<tag>-<key>` tokens of the material line (`TAB-Comega`, ...) stop the run by name; a row key its model does not
  read stops it too. `[IGLOO-Models] breakup` and the line's `breakup=<model>` are unchanged.
- Reflection: a parcel that grazes a symmetry face (below 2 % incidence) is set back 1 % of its diameter
  (`graze-standoff`), no longer a fixed 1e-6 m; with `corner-clear` it stands off every symmetry face of its cell.
- Docs: the user guide is split by topic (Run Settings, Materials & Models, Material Properties, Integrator, Wall
  Erosion), the theory pages hold the physics only, a Code Map serves developers, and Getting Started lists the
  whole Hydra suite.

### Removed

- The Monolith timing harness (`tests/bench/monolith/`) and the `IGLOO_IO_PROBE` configure option: the harness, its
  I/O probe and its measured-performance table are now the igloo-bench repository, which builds the probe through
  a CMake project hook.

### Fixed

- Combustion: the burnout removal of a burning parcel (ODE models 5 and 8) requires the parcel to burn, at or above
  `T-ign` under `Beckstead` and `T-burn` under `direct`; a parcel at the removal mass that does not burn stays an
  inert parcel instead of being handed to the gas. The evaporating models 2 and 4 are unchanged.
- Combustion: a `combustion=direct` drop at its removal mass is removed from the temperature its burning branch
  burns from, `T-burn` within 1e-10 (`directOnset`, shared by both tests). A drop whose step into `T-burn` ended in
  that margin burned on past `d-burnout` to a solver failure instead of being removed (18 of the 25 drops of
  `tests/combustion/burnout-direct`).
- Injection (3-D): a parcel pinned on a warped injecting face is moved inside its cell; where the face bulged
  outwards it was never injected (2.4 % of the injecting area of a star grain).
- Breakup at gas order 2 with `H-sdirk4`: the first step of a parcel read the gas before it was set, so a drop could
  get a non-finite Weber number and never break up.

## [1.0.0] - 2026-11-16

### Added
- Initial public release of IGLOO, an open-source Lagrangian particle solver written in modern Fortran.
- Lagrangian particle tracking through a steady background gas field, integrating particle position, velocity, temperature, and diameter.
- Aerodynamic drag and heat transfer models, including multiple drag laws, Nusselt-number correlations, and optional radiative heat exchange.
- Evaporation models, including the d²-law, CEM, CEM-B, Abramzon–Sirignano, and Tonini–Cossali formulations.
- Aluminium particle combustion based on the Beckstead burn law.
- Secondary breakup models: Pilch–Erdman, Reitz–Diwakar, Reitz-KHRT, TAB, and ETAB, including child-particle generation.
- Particle injection at assigned positions and through boundary patches, with support for stochastic particle-size distributions.
- Eulerian feedback through the deposition of particle statistics and source fields onto the gas mesh.
- Adaptive ODE integration using explicit DOPRI5 and stiff implicit SDIRK4 schemes.
- Parallel particle tracking using OpenMP, with optional hybrid MPI and OpenMP execution.
- Tecplot-based input/output, including particle trajectories, Eulerian fields, and scatter-cloud data.
- Build and installation scripts, project documentation, and a verification and validation test suite.

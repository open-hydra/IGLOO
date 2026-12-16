# Changelog

All notable changes to IGLOO are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Cut-overlap meshes: the boundary codes 105 and 106 (an owner block's facelets on the cut, the cut block's facelets
  inside the owner; a chimera record's payload, layer-1 donors kept) and the cut file `INPUT/<prefix>cut.txt` that
  ATLAS's BCB writes beside `bc.txt` are read and checked at setup (`Lib_Cut.f90`, module `IGLOO_cut`): each
  inconsistency of the file, of the 105/106 donors and weights (a donor, a piece or a record outside its pair
  included), a chimera record beside them and an inlet the owner covers stops the setup with its reason, and the
  setup line counts the pairs, facelets, cut cells, groups and retired cells. Volumes are checked against IGLOO's to
  1e-9 relative. A valid cut-overlap mesh is tracked at gas order 1 (below); at gas order 2 the setup stops with
  `IGLOO: gas-order 2 on a cut-overlap mesh is not supported by this version`.
  `IGLOO_Mod_Exchange` answers `owner_of`, `cut_class` and `group_volume` for a cell. `tests/tools/make_cut_case.py`
  writes cut-overlap fixtures of axis-aligned blocks by BCB's rules. Tests `test_cut_reader`, `refuse-cut-*` (a
  case per check, five accepted controls at gas order 2); `refuse-cut-code` and `refuse-cut-code-106` (105/106 records without the cut
  file) stop at the missing file. See docs/user/reference/connected-faces.md.
- Cut-overlap meshes, what the parcels deposit.
  A parcel's deposits go to the cell holding its geometry cell's data (`IGLOO_cut`'s `deposit_cell`: the cell, or
  its group's holder) at both gas orders, a per-volume (Eulerian) deposit divided by the volume those data refer to
  (`deposit_volume`), and the accumulators keep the geometry cells' shape there at gas order 2; the absorbed, removed
  and held mass and the absorption and removal shares are written and read on that cell. The mollifier smooths such
  a mesh on the cells' own volumes with no flux across a face of a retired cell (`binomial_smooth`, `sweepLinked`
  and `mollifyBlocks` take the closed faces as an optional argument; without it their arithmetic is unchanged), a
  group carried by both members during the passes and gathered on its holder after them (`cut_smooth`), and the log
  prints the deposited composite before and after the smoothing. `source.tec` and `euler<fam>.tec` end with the
  cells' `cut_class` there. `IGLOO_Mod_Exchange`'s `add_absorption_rate`, `add_removal_rate` and `add_birth_rate`
  refuse a retired cell and a group's other member with their reasons; a birth starts at the position its cell
  stands for (a cut cell's open centroid). Tests `test_cut_owner`, `test_mollify_blocks` U-C1..U-C8.
- Cut-overlap meshes, the tracking (gas order 1): a point of a cut block that its owner block covers is the owner's.
  Each cell search that places a parcel in a cut or retired cell (`findParticle`, the connected-cell search, the
  injection, the births of a coupler, which are now located by the cell search there) hands it to the owner's cell
  holding it, searched from the cell's seeds (`claimOwner`); a step starting in a cut cell ends where it enters the
  owner, on the nearest piece's plane; a parcel leaving the owner through a 105 facelet continues in the cut block
  through the facelet's donor, one leaving the cut block through a 106 facelet is placed by the cell search (the
  owner's cell holding it) or, held by no block, lost there.
  The log prints per sweep the entries into and exits from the owner blocks, the retired cells' points no owner cell
  held and the parcels lost at a 106 facelet. Tests `cut-box-cross` (a parcel crossing G, H and G again: the box as
  one block's trajectories and fields), `cut-box-shift` (each owner cell's share against Stokes relaxation),
  `cut-box-shift-mollify`, `repeat-cut-shift`, `threads-cut-box-shift-mollify`, `mpi-consistency-cut` (MPI builds;
  the consistency gate compares the cut-overlap log lines), `test_cut_owner` W6 and W7.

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

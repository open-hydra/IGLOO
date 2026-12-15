# INFO — repeatability/out-sweep and out-sweep-wall (the non-writing sweep of `set_output`, **GREEN**)

## What they run
`tests/support/outsweep.f90`, three sweeps through the same steady gas: sweep 0 `set_output(.true., '')`, sweep 1
`set_output(.false., '-n')`, sweep 2 `set_output(.true., '-s2')`; then the reference run in `ref-all/`
(`outsweep all`: every sweep written, the same tags). After each solve the driver dumps the source, euler and wall
arrays raw to `OUTPUT/mem-<sweep>.bin`. One thread (`OMP_NUM_THREADS=1` in the registration): the grid sums are
`!$OMP ATOMIC` updates, whose order is the thread schedule's.
- `out-sweep` (this directory): tab-e2e's box (`INPUT` symlinked to `../../breakup/tab-e2e/INPUT`), one TAB
  material, every particle stream on (trajectories with the adim columns, outloc, planes at x = 0.05 m, snapshot at
  time-end 0.01 s, scatter, injection), source and euler fields.
- `out-sweep-wall` (`../out-sweep-wall/`, `INPUT` and `input.ini` symlinked to `erosion/wall-flux`'s): five NoDrag
  streams of A and B, four of which hit the 301 wall; `[IGLOO-Erosion]` on, so the wall sums are in the dumps and
  `wall.tec` among the files.

## What `tools/check_outsweep.py` gates
- S0 the solver's notice of each sweep, in order (the witness that `set_output` reached `solve`), and `writeout`'s
  notice once, after the non-writing sweep.
- S1 the dumps are whole and sweep 0 deposits something.
- S2 sweep 1's arrays are the reference's sweep 1 (the same sweep written) byte for byte; S3 sweeps 0 and 2 too.
- S4 no file carries the tag `-n`.
- S5 the particle files of the case's kinds have rows under each written sweep's own name (untagged and `-s2` here,
  `-n` in the reference), and the grid files it names exist under the same names (`source`, `euler1`; `source`,
  `wall` in `out-sweep-wall`); every `.dat` and `.tec` of the reference but its `-n` files is here; every `.dat` and `.tec`
  here is the reference's file of the same name byte for byte.
- S6 every line the solver printed in each sweep is the reference's line (the two notices and the grid writer's
  lines aside): the counters and warnings of the non-writing sweep are those of the same sweep written.

## RED
- The outloc file opened in a non-writing sweep (the `if (self%wroteLast)` of `solve` around its open removed): the
  file is open but no block reaches it, the loop's end aborts the run (`IGLOO: a parcel of the loop left no block for
  a particle file`, `ps_end` in records.f90) and the exit gate fails.
- One source value moved by one ulp in a non-writing sweep (a planted line at the end of `solve`, after the finalize,
  `if (.not. self%wroteLast) self%source(1)%sourceEn(1,1,1) = nearest(self%source(1)%sourceEn(1,1,1), 1._R8)`): S2,
  1 value.
- `writeout` not returning after a non-writing sweep: S4 (`source-n.tec`, `euler1-n.tec`) and S0.
- The scatter sizing pass skipped in a non-writing sweep (`.and. self%wroteLast` on the `if (scatOn)` that holds it):
  S6, sweep 1 without its `>> scatter cloud` line.
- `partFileName` without its tag (every sweep's particle files under the untagged names, in both runs): S5, the
  `-s2` particle files of every kind missing here and the `-n` ones in the reference (12 lines in `out-sweep`, 8 in
  `out-sweep-wall`). Every sweep of these decks writes the same bytes, so only the names tell the sweeps apart.

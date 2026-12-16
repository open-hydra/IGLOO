# INFO — infrastructure/particle-format (binary particle files against the text ones, **GREEN**)

## Case
tab-e2e's box (`INPUT` symlinked to `../../breakup/tab-e2e/INPUT`): a uniform gas, one TAB material, every particle
stream on: trajectories (`traj-variables = all`, `out-time = on`), outloc, planes (x = 0.05 m), snapshot (`time-end`
0.01 s), scatter, injection. The harness's run writes the text files; `check.py` runs the same deck with
`[IGLOO-IO] particle-format = binary` into `ref-binary/` (the harness's thread count) and `ref-binary-omp1/` (one
thread).

## What `check.py` gates
- PF0 both binary runs end normally; six `.bin` files, no particle `.dat`.
- PF1 magic, version, stream code, size = header + whole rows, rows = the text file's.
- PF2 the header's `variables=` line, group count and scatter zone line are the text file's.
- PF3 every value against the text token at its place: integers equal; reals within half a unit of the token's last
  printed digit plus one double ulp (`F12.6`/`F10.6` 5e-7; `E13.6E2` 5e-7 times the printed power of ten, at most
  5e-6 relative; `ES16.8E2` at most 5e-9 relative); group, ID, parent and image those of the row's text zone.
- PF4 `scripts/igloo_particles.py --to-tec` against the text file, line for line: header and zone lines equal; each
  numeric token equal to the text's or both within their half units of the last digit (one value rounded twice).
- PF5 the one-thread run's `.bin` files are the same bytes.

The values are not checked bit for bit here (print precision cannot see a float32 rounding: on a fake file a mass
column rounded to float32 passes PF3); `test_particle_bin` checks the words exactly.

## RED
- Two columns written in the wrong order: PF3 (on a file of the layout with Y and Z swapped: 6 fails).
- One trajectory row's image left at 0 after a 201 wrap: not reachable in this box (no 201 face); `test_particle_bin`'s
  trajectory block fails on it (word 3 of its third row).
- The key absent from the registry: PF0, both binary runs stop on `IGLOO: unknown key in a section of input.ini`.

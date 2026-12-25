# INFO — infrastructure/atomic-output (how a sweep's files take the place of the previous ones, **GREEN**)

## Case
drag-stokes's box (`INPUT` symlinked to `../../standard/drag-stokes/INPUT`) with `out-file = E+S`: one sweep writes
the grid files `source.tec` and `euler1.tec` (the stream writer; ORION's writer when it fails) and the particle files
`trajectories-A.dat`, `scatter-A.dat`, `outloc-A.dat`, `injection-A.dat`. `check.py` runs the deck seven times, each
in `OUTPUT/<leg>/` with one key added to `[IGLOO-IO]`, at one thread.

## What `check.py` gates
- L1 `ref`, the key absent: exit 0, the six files, no temporary file (`<stem>.part.<ext>`, `<name>.part`) left, the
  log line `>> Output files: atomic-output = true (the default)`.
- L2 `nosync`: the six files L1's byte for byte, no temporary file, the log line of the mode.
- L3 `open`: a directory at the temporary names `source.part.tec` and `trajectories-A.part.dat`, and a previous
  `source.tec` and `trajectories-A.dat`: exit 0, `[WARNING] OUTPUT/<file> was not written (status N)` with N > 0 once
  for each of the two, the two previous files as they were, the four others L1's.
- L4 `full`: every file limited to 100 KiB (`RLIMIT_FSIZE`, `SIGXFSZ` ignored: a disk full past that size) and L3's
  previous files: one warning for each file of L1 larger than the limit (`source.tec`, `euler1.tec`,
  `trajectories-A.dat`: a write that fails in the middle of the file), each previous file as it was, the three
  smaller files L1's, no temporary file left.
- L5 `inplace`, `atomic-output = false`, with L3's directories: no warning, the six files L1's (written in place, the
  temporary names never opened), the directories still there and empty.
- L6 `leftover`: the temporary files of a killed run, `source3.part.tec`, `euler2.part.tec`,
  `trajectories-B.part.dat` (IGLOO's) and `gas-field.part.tec`, `notes.part` (not IGLOO's): IGLOO's three removed at
  set-up, before the first file is written (the log line `[IGLOO] 3 temporary file(s) ... removed` before the first
  `Writing tec-fomat file`), the two others kept, the six files L1's.
- L7 `late`: regular files planted while the run is held after its set-up (`SIGSTOP` at the log line of the sweep's
  guards, `SIGCONT` after the plant): `source-late.part.tec` (IGLOO's) and `gas-late.part.tec` (not IGLOO's): IGLOO's
  removed at the normal end (the log line `[IGLOO] 1 temporary file(s) ... removed` after the last `Writing tec-fomat
  file`), the other kept.

An invalid value is `refuse-atomic-output` (`refusals/atomic-output`).

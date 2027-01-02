# INFO — mpi/atomic-output (a particle file that cannot be written on two ranks, **GREEN**)

`check.py <mpiexec> <numproc-flag> <IGLOO> <stepdrive>`. A steady sweep: mpi/consistency's deck (its `input.ini`,
`INPUT` symlinked) on two ranks, one thread each; `check.py` launches `mpiexec` itself, five times, in
`OUTPUT/<leg>/`. Each rank writes its shard `<kind>-<mat>.rank<r>.dat` (rank 1's
under the temporary name `<kind>-<mat>.rank1.part.dat`, without a sync), the ranks agree on whether every shard is
whole, and the root merges them into `<kind>-<mat>.dat` under its own temporary name.

- P1 `ref`: exit 0, the rank witness `MPI ranks = 2`, the merged files, no shard and no temporary file left, no
  warning.
- P2 `shard`: a directory at rank 1's temporary shard of the trajectory file and a previous `trajectories-<mat>.dat`:
  exit 0, the root's warning `[WARNING] OUTPUT/trajectories-<mat>.dat was not written (status N)` once (N = 30 with
  ifx), the previous file as it was, rank 0's shard of it removed too, every other file P1's.
- P3 `merge`: a directory at the merged exit file's temporary name `outloc-<mat>.part.dat`: exit 0, the warning once
  for `outloc-<mat>.dat`, no `outloc-<mat>.dat`, its two shards kept (the sweep's only copy of the exit records),
  every other file P1's.

A full device: a symbolic link to `/dev/full` at a name the run writes. Every write past the run-time library's
buffer fails (`ENOSPC`); a gfortran build reports no error for the last write of its buffer, on the write, the flush
or the close, and the size check at the close (`close_output`: the file's size on the disk after the close against
the unit's) makes it a failure, status 9001 (ifx reports the write, status 38). The legs that rename the file run
with `atomic-output = nosync`: the sync of a device fails by itself (`EINVAL`), which would warn whatever the write.

- P4 `fmerge`: `atomic-output = nosync`, the link at the merged exit file's temporary name `outloc-<mat>.part.dat`
  and a previous `outloc-<mat>.dat`: exit 0, the warning once, the previous file as it was, its two shards kept, the
  link removed; every other file P1's.
- P5 `fshard`: the link at rank 1's temporary shard of the trajectory file and a previous `trajectories-<mat>.dat`:
  exit 0, the warning once, the previous file as it was, no shard of it and no link left; every other file P1's.

RED: each rank keeping its own status (no collective): rank 0 commits its shard, the root's merge stops on the
missing one (`rank-file merge: cannot open shard`, exit 1); rank 0's shard not removed when another failed: P2's
`trajectories-<mat>.rank0.dat` stays; the shards deleted after a failed merge: P3's two shards gone. On a gfortran
build (with Intel MPI's gfortran modules) without the size check at the close: P4 no warning, the link renamed over
`outloc-<mat>.dat` (the previous file lost), the shards deleted; P5 the root's merge stops (`rank-file merge: the
index does not tile the shard OUTPUT/trajectories-<mat>.rank1.dat`, exit 1): rank 1's shard, renamed, holds nothing.

A time-accurate run in block mode: `stepdrive --owner 0,1` on two ranks, one thread each, once per leg (K6, K8 and
K9 twice). Deck: a
two-block box (`tools/make_box_case.py --blocks 2 --no-inlet --outlet-code 301 --ug 0`), `coupling/step-wall`'s
`input.ini` (binary particle files, erosion), `erosion/wall-flux`'s `phase.txt` and `properties.dat`, the nine parcels
of `coupling/ta-rank-wall` in both blocks; `out 1 1e-5 1 1 number 0 0 0 OUTPUT/popout-e.bin`: one step, then an
output (`source-1`, `wall-1`, the merged `snapshot-<mat>-1.bin`, `popout-1.bin`); the exit records `outloc-<mat>.bin`
merged at the step.

- K1 `ref`: exit 0, the rank witness, those files, no shard and no temporary file, no warning; each snapshot holds
  every parcel of its material.
- K2 `shard`: a directory at rank 1's temporary snapshot shard `snapshot-A-1.rank1.part.bin` and a previous
  `snapshot-A-1.bin`: exit 0, the root's warning once (status 30 with ifx), the previous file, no shard of it left,
  every other file K1's.
- K3 `merge`: a directory at the merged snapshot's temporary name `snapshot-A-1.part.bin` and a previous file: the
  warning once, the previous file, both shards kept, each holding a parcel row; the others K1's.
- K4 `false`: `[IGLOO-IO] atomic-output = false`, K3's directory and one at the exit record's temporary name
  `outloc-A.part.bin`: no warning, every file K1's (written in place).
- K5 `record`: a directory at rank 1's shard of the exit record `outloc-A.rank1.bin` (a record of the steps, its
  shards opened under their own names): exit 0, the warning once for `outloc-A.bin` (status 30), no `outloc-A.bin`
  and no shard of it; the others K1's.
- K6 `status`: `stepdrive --owner 0,1 popstat <path>`, the root writing the population, each rank's status in its
  own log (`OUTPUT/step-log.rank<r>.txt`): `OUTPUT/p.bin` gives 0 on both ranks and the file; `OUTPUT/none/p.bin` (no
  such directory) the same status on both (29 with ifx), no warning, no file.
- K7 `replace`: a directory at the exit record's temporary name `outloc-A.part.bin` and a previous `outloc-A.bin`: the
  step that begins the record replaces it whole or not at all: the warning once, the previous file, both shards of
  the step kept; the others K1's.
- K8 `append`: two parcels of A aimed at the wall, one leaving in the first step, one in the second: the run above
  (`outloc-A.bin` with one row), then a directory at `outloc-A.part.bin` and a run continued from its population file
  (`out 1 1e-5 1 1 number 0 1 1 OUTPUT/popout-f.bin OUTPUT/popout-e.bin`): the record is appended to in place, as by
  design: no warning, the first run's bytes followed by one more row, no shard left.
- K9 `begin`: K8's parcels for two steps (`out 1 1e-5 2 2 number 0 0 0 OUTPUT/popout-e.bin`), against the same run
  without an obstacle: K7's directory and previous file, the directory removed after the first step by the driver
  (`--after-step 1 "rmdir OUTPUT/outloc-A.part.bin"`): the warning once for `outloc-A.bin`, then the record begun
  again at the second step: the clean run's header and its rows after K8's first run (one row), not the previous file
  with this run's rows after it; no shard or temporary file left; the other files the clean run's.
- K10 `fmerge`: `atomic-output = nosync`, the link to `/dev/full` at the merged snapshot's temporary name
  `snapshot-A-1.part.bin` and a previous `snapshot-A-1.bin`: the warning once, the previous file, both shards kept,
  the link removed; the others K1's.
- K11 `fappend`: K9's clean run with the exit record replaced by the link after the first step (`--after-step 1 "ln
  -sf /dev/full OUTPUT/outloc-A.bin"`): the second step's rows appended in place to a full device: the warning once
  for `outloc-A.bin`, the link still there, the two shards of that step kept; the root's cut-back of the device fails
  (`truncate` refuses it): ` [WARNING] OUTPUT/outloc-A.bin: the step's rows could not be cut off (status <n>): the
  record's length is unknown to the saves of this run` once, and both saves after it (`popout-1.bin`,
  `popout-e.bin`) record the length -2 with the warning ` ... its length at the save is unknown (a step's failed
  write could not be cut off): ...` once each; the other files the clean run's.
- K12 `cutback`: K8's parcels and a third of A that leaves at the third step, 4 steps, against the same run with
  `--sizes`; the step of the second exit limited on every rank to one byte past the record's size before it
  (`stepdrive --fsize k L --fsize k+1 -1`; the shard of a rank holds one row, under L): the root's merge fails, the
  warning once and ` [WARNING] OUTPUT/outloc-A.bin: the step's rows dropped, the record cut back to the <n> bytes it
  held before the step` with its size before the step; `outloc-A.bin` the clean run's without that step's row (the
  later step appended); `popout-1.bin` records its length and check; no shard left.
- K13 `false`: `atomic-output = false`, K8's parcels and one of A at x = 0.5 mm leaving through the outlet at x = 0
  at the first step (an exit on each rank), 2 steps; the first step limited to its header and one row plus one byte
  (each rank's shard fits, the merged file does not): the merged file written in place fails, ` [WARNING]
  OUTPUT/outloc-A.bin: the step's rows dropped, the file removed: the next step that writes the record begins it`;
  no file after the first step (`--after-step 1 "test ! -e ..."`: the driver stops on a file there), the record the
  clean run's header and its step-2 row.
- K14 `link`: K13's limit at the default mode with a link at `outloc-A.bin` to a file not yet there
  (`../tgt-outloc-A.bin`; a link is written in place: its temporary name is the link itself, and the merge's open
  makes the target): the warning once, ` [WARNING] OUTPUT/outloc-A.bin: the step's rows dropped, the file emptied
  (kept at its path): the next step that writes the record begins it` once, after the first step the link there and
  its target 0 bytes (`--after-step 1 "test -L ... && test -f ... && test ! -s ..."`), the record begun at the second
  step through the link: read through it, the clean run's header and its step-2 row.
- K14d `device`: a link to `/dev/full` at `outloc-A.bin`, 2 steps: each step begins the record and fails, the warning
  and ` ... the file kept at its path, not emptied (status <n>): ...` twice, the link to `/dev/full` kept, the two
  shards of the last step kept (as after every failed merge), `popout-e.bin` records no exit record of the run (-1).
- K16 `temp`: the default mode, a link to `/dev/full` at the record's temporary name `outloc-A.part.bin` and a
  previous `outloc-A.bin`, K13's parcels: the first step's merge fails after its open: the warning once, nothing
  removed or cut back, after the first step the previous file unchanged and no temporary name (`--after-step 1 "cmp -s
  ... && test ! -e ..."`), the record begun at the second step: the clean run's header and its step-2 row. It passes
  also on the library that keeps a failed step's bytes: it pins that only a file written in place is removed.
- K15 `back`: K12's parcels, 4 steps, the exit record replaced by the link after the first step and put back (the
  first step's file) after the second: K11's warnings, the saves at step 4 and at the end record the length -2
  though the file put back ends a row, and the later steps' rows appended to it: the clean run's record without the
  second step's row.

Where a leg changes the exit record (K5, K7, K9, K11), its population files are compared without their record
section, which holds that record's length and check at the save.

RED on main's library, which keeps a failed step's bytes: 22 failing checks, K11 3, K12 3, K13 5, K14 5, K14d 1, K15
5; K11 and K15 no warning of a cut-back, the saves record the other reason or K15's file put back; K12 the merged byte
of the failed step kept, the later row behind it, the save -2; K13 a fragment left after the first step (the driver
stops); K14 the target keeps the failed step's bytes (the driver stops); K14d the link kept, no warning of what was
done with it. On the library that removes whatever a failed first write began, K14 and K14d fail (8 failing checks:
K14 5, the link removed after the first step, the driver stops; K14d 3, the link removed after the first step and the
record written as a file at the second).

RED (each on its own build): the merge going on after a rank's shard failed: K2 and K5 stop (`cannot open shard`,
exit 1); the merged snapshot written in place: K3 no warning, the previous file replaced, no shard; the ranks'
agreement left to the files of `ps_create` (not the exit record's shards): K5 stops (`cannot open shard
OUTPUT/outloc-A.rank1.bin`) and rank 0's shard stays; the exit record's shard opened without a status: K5 a run-time
error on rank 1 (exit 255); `write_population` without the root's status on the other ranks: K6 POPSTAT 0 / -999 and
29 / -999 (rank 1 keeps the driver's sentinel); the exit record replaced in place at its first step: K7 no warning,
the previous file replaced, no shard; the append made through the temporary name: K8 the warning, the record not
appended to; the merged files' mode ignored (always a temporary name): K4 two warnings; the record left begun after
its first step failed (the library before the record's state): K9 the previous file with this run's row after it;
the root's merge status not broadcast: K9 stops (`shards disagree on a header line`); the state never cleared by
the merge: K9's clean run keeps one row of its two; on the gfortran build without the size check at the close, K10
no warning, the link renamed over `snapshot-A-1.bin`, the shards deleted, and K11 no warning, the shards deleted.

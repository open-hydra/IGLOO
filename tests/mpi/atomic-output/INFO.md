# INFO — mpi/atomic-output (a particle file that cannot be written on two ranks, **GREEN**)

mpi/consistency's deck (its `input.ini`, `INPUT` symlinked) on two ranks, one thread each; `check.py` launches
`mpiexec` itself, three times, in `OUTPUT/<leg>/`. Each rank writes its shard `<kind>-<mat>.rank<r>.dat` (rank 1's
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

RED: each rank keeping its own status (no collective): rank 0 commits its shard, the root's merge stops on the
missing one (`rank-file merge: cannot open shard`, exit 1); rank 0's shard not removed when another failed: P2's
`trajectories-<mat>.rank0.dat` stays; the shards deleted after a failed merge: P3's two shards gone.

# Parallel Execution

IGLOO shares out the **parcels**: among the MPI ranks first, then among the OpenMP threads of each rank. The mesh is
never split.

```mermaid
flowchart LR
    all["the parcels"]
    r0["rank 0"]
    r1["rank 1"]
    t0["its threads"]
    t1["its threads"]
    out["OUTPUT/<br/>the same files as a serial run"]
    all --> r0 --> t0 --> out
    all --> r1 --> t1 --> out
```

## Choose ranks and threads

```bash
export OMP_NUM_THREADS=20
mpirun -n 4 /path/to/bin/IGLOO
```

- **Memory.** Every rank holds the whole mesh and gas field, so memory grows with the ranks but not with the threads
  ([Memory per rank](../development/parallelization.md#memory-per-rank)).
- **Reading the gas.** Rank 0 reads the gas file on its own threads and sends it to the others, so few threads per rank
  slow the start of a large case.
- **Writing the fields.** Rank 0 alone writes them, on its threads.

Measured times for several splits are in [Measured performance](../development/parallelization.md#measured-performance).

## What does not change

- **The particle files** are the same bytes at every number of threads and ranks, for one executable and one input.
  Each rank writes its own part, and rank 0 merges them under the names of a serial run.
- **The fields** on the mesh are sums over the parcels, so they can differ by round-off. With one thread per rank they
  are the same bytes at every run with the same number of ranks.

## Faster output

For a run that writes much output, put `OUTPUT/` in memory:

```bash
mkdir -p /dev/shm/$USER/my_case && ln -s /dev/shm/$USER/my_case OUTPUT
```

Copy the results to disk when the run ends.

How it works inside: [Parallelization](../development/parallelization.md).

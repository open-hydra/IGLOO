# Run a Case

From a prepared [case directory](case-directory.md) to its results.

## 1. Check the case

The case needs `input.ini`, the three files ATLAS writes in `INPUT/`, the gas file and an `OUTPUT/` directory
([The files a case needs](case-directory.md#the-files-a-case-needs)).

## 2. Launch IGLOO

```bash
ulimit -s unlimited           # IGLOO requires a large stack
export KMP_STACKSIZE=100M     # Intel compilers: explicit stack for OpenMP threads
export OMP_NUM_THREADS=4      # number of OpenMP threads (default: system decides)

cd my_case/
mkdir -p OUTPUT
/path/to/bin/IGLOO
```

!!! warning "Stack size"
    Set the stack size before every run. The integration of a parcel (the cell-crossing tests and the work arrays of the
    ODE solver) needs more than the default system limit.

With MPI ranks (a build with `--use-mpi`), with or without threads inside each rank:

```bash
export OMP_NUM_THREADS=4
mpirun -n 2 /path/to/bin/IGLOO
```

[Parallel Execution](parallel.md) explains how ranks and threads share the work.

## 3. Check the log

IGLOO prints its progress to stdout and fatal errors to stderr. Compare what it prints at the start with what you meant,
above all before a long run: [The startup log](log.md#the-startup-log).

## 4. Find the output

| File of `OUTPUT/` | Holds |
|---|---|
| `trajectories-<mat>.dat` | [the trajectories](reference/output-files.md#trajectories) |
| `outloc-<mat>.dat` | [where and how each parcel ended](reference/output-files.md#exit-locations) |
| `scatter-<mat>.dat` | [the scatter cloud](reference/output-files.md#scatter-cloud) |
| `source.tec`, `euler<fam>.tec` | [the fields on the mesh](reference/output-files.md#field-output) |

The others depend on the settings: [Output Files](reference/output-files.md).

## Run a verification case

Every end-to-end case under `tests/` is a runnable simulation directory:

```bash
cd tests/infrastructure/db-2daxi/
rm -rf OUTPUT && mkdir OUTPUT
OMP_NUM_THREADS=4 ../../../bin/IGLOO      # run
python3 check.py                          # oracle gate
```

## Input and output settings of the environment

| Variable | Effect |
|---|---|
| `IGLOO_TEC_FAST=0` | the gas file is read, and the fields are written, by ORION ([The gas file](gas-field.md#the-gas-file), [Field output](reference/output-files.md#field-output)) |
| `FORT_BUFFERED=true` | with the Intel runtime, buffers the grid files written under `IGLOO_TEC_FAST=0` (`source.tec`, `euler<fam>.tec`), which otherwise make one system call per line |
| `IGLOO_IOBUF_BYTES` | the memory budget of the particle files ([The order of the particle files](reference/output-files.md#the-order-of-the-particle-files)) |

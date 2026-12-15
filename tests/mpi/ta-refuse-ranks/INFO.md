# ta-refuse-ranks

A time-accurate run (deck A, `../../coupling/step-deck-a`, with `step-begin`'s `input.ini` and population) under
`mpiexec -n 2` must be refused at set-up: `Lib_INI.f90 check_time_accurate` stops with `IGLOO: [IGLOO-Numerics]
time-accurate = true runs on one MPI rank`. `check.py` requires the rank witness (`MPI ranks = 2`: a serial binary
refuses nothing), a non-zero exit (128 from Intel MPI's `mpiexec`), the payload in `run_err.txt` and nothing placed.

RED: the check without its rank line: the run passes set-up and stops later on another message (exit 128, the payload
missing).

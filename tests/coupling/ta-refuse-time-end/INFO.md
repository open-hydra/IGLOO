# ta-refuse-time-end

A time-accurate run must refuse a parcel end time (`[IGLOO-Parameters] time-end`, the steady sweep's snapshot clock)
at set-up: `Lib_INI.f90 check_time_accurate` stops with the message the case registers (`tests/CMakeLists.txt`),
checked by `tools/check_refusal.py` (exit code, payload, nothing placed or written).

RED: `check_time_accurate` without its `time-end` line: the payload is not in `run_err.txt` (the gate fails).

# ta-refuse-partbin

A time-accurate run must refuse binary particle files (`[IGLOO-IO] particle-format = binary`: its exit records are text) at set-up: `Lib_INI.f90 check_time_accurate` stops with the message the case registers (`tests/CMakeLists.txt`), checked by `tools/check_refusal.py` (exit code, payload, nothing placed or written).

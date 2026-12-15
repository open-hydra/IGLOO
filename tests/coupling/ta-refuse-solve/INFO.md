# ta-refuse-solve

A time-accurate run is advanced by the step interface (`src/lib/coupling/IGLOO_Mod_Step.f90`), never by the steady sweep: `bin/IGLOO` on a time-accurate `input.ini` sets up (an empty population here) and `obj_IGLOO%solve` stops with a pointer to the step interface, checked by `tools/check_refusal.py`.

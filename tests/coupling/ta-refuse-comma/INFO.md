# ta-refuse-comma

A time-accurate run reads its initial population at set-up and must refuse a line holding `,` (10 blank-separated tokens; a list-directed read would take 11 values): `IGLOO_Mod_Population` `readText` returns the reason and `loadPopulation` stops with it, checked by `tools/check_refusal.py` (exit code, payload, nothing placed or written).

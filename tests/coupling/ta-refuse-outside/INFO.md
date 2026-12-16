# ta-refuse-outside

A time-accurate run reads its initial population at set-up and must refuse a parcel outside the domain (x = 0.2 in a box 0.15 long): `IGLOO_Mod_Population` `readText` returns the reason and `loadPopulation` stops with it, checked by `tools/check_refusal.py` (exit code, payload, nothing placed or written).

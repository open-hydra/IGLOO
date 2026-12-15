# ta-refuse-tokens

A time-accurate run reads its initial population at set-up and must refuse a line of 11 tokens under the 10-token header: `IGLOO_Mod_Population` `readText` returns the reason and `loadPopulation` stops with it, checked by `tools/check_refusal.py` (exit code, payload, nothing placed or written).

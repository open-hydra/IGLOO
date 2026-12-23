# ta-refuse-ppc-absent

A time-accurate run whose bc file holds inlet cells (code 401, 25 cells of `evaporation/asm-box`) and no
`[IGLOO-BC] parcels-per-cell`: refused at set-up, after the bc file and before any pinning
(`IGLOO: [IGLOO-Numerics] time-accurate = true with inlet faces needs [IGLOO-BC] parcels-per-cell (0 = no
injection)`), checked by `tools/check_refusal.py` (no "Placing particles" in the log).

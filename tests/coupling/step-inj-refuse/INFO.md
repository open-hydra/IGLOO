# step-inj-refuse

The set-up refusals of time-accurate injection, through `stepdrive run` (set-up stops: the exit code
`IGLOO_ERROR_STOP_RC`, the text in stderr, no `Placing particles` in stdout), on decks built at test time from
`tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1`.

| Leg | Input | Expected |
|---|---|---|
| F1 | outlet coded 405 (`--outlet-code 405`), N = 1 | `... injects through codes 401-403, 411 and 413 only: the bc file holds code 405 (no inlet payload)` |
| F2 | the same, N = 0 | 5 steps, no pinning, no notice (the pinning would read the payload a 405 cell lacks) |
| F3 | field 1 = 0 in every inlet cell, key absent | `... with inlet faces needs [IGLOO-BC] parcels-per-cell (0 = no injection)` |
| F4 | N = -1, N = 2.0, N = 1000000000 | `IGLOO: [IGLOO-BC] parcels-per-cell must be an integer from 0 to 999999999` |
| F4 | N = 999999999, the largest accepted | one step, the notice `4 sites, 4 points, parcels-per-cell = 999999999` |
| F5 | `parcels-per-cell = -` on deck J | F3's text: `-` is the registry's default, the key not set |
| F6 | deck J, cell (2, 1) of radius (field 6) 0, Dirac law, N = 3 | `IGLOO: time-accurate injection: face cell (1,1,2,1), family 1: its size law gives no positive diameter (field 6, the radius, is 0.0000E+00)`, no step (the pinning runs first) |
| F7 | the same, cell (1, 2) of radius -1e-6 m | the same text for (1,1,1,2), `is -1.0000E-06` |

The word 1.5 and the absent key on `evaporation/asm-box` are `ta-refuse-ppc-word` and `ta-refuse-ppc-absent`
(`tools/check_refusal.py`). The limit of 9 digits keeps N + 1 a default integer. RED: on a build without the key, F1,
F2, F4, F5 stop on the unknown key (another text); a limit of 10 digits runs N = 1000000000, one of 8 digits refuses
999999999; a census that counts only loaded cells fails F3 (no stop); a reader that takes `-` for a word fails F5
(the word's text). Without the radius refusal F6 stops at the first release's offer (step 11) with another text, `IGLOO:
time-accurate offer: parcel 3 has a drag or heat rate that is not finite in cell 1 1 2 1` (m = 0, the rates 0/0), and
F7 runs its 30 steps with a parcel diameter of -2e-6 m; a refusal of a zero radius only fails F7. A Rosin-Rammler or
LogNormal law of radius 0 already stops at the pinning's own draw, with that law's text (Rosin-Rammler, measured:
`[ERROR] Rosin-Rammler distribution: x0 and n must be positive.`, no step; LogNormal, in the code: `[ERROR]
sampleDiameter: LogNormal mean must be positive.`); a spread (field 7) not positive reads as the Dirac law.

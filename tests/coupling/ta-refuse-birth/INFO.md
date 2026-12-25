# ta-refuse-birth

A time-accurate run takes no birth: `add_birth_rate` queues new parcels of a 0-group line for the steady sweep
(`solve`), which a time-accurate run never takes, so the call stops (`stepdrive birth`), judged by
`tools/check_refusal.py` in `OUTPUT/`. Deck A (`../step-deck-a`: box 0.15 x 0.05 x 0.05 m, 60 x 5 x 5 cells, gas at
rest at 600 K) with `infrastructure/zero-group-line`'s phase file (A 1, B 0) and `infrastructure/two-mat`'s properties,
no population file; the birth asked: 1e-6 kg/s of B in cell (10, 3, 3) at 1 m/s along x, 600 K, 10 um, one a steady
run takes.

A driver that returns from the call logs `BIRTH |<why>|` and, after one step of 1 stage, `LIVE <parcels of B>
<births queued>`; the check prints them when it fails.

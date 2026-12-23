# step-inj-codes

The release of the four other inlet codes of a time-accurate run: its mass flow, velocity and temperature are a
steady parcel's (`initializePart`), its mass the face's inflow since the last release. Deck J of step-inj-train with
its four face-1 cells rewritten at test time, in site order: 402 (gp 0.5 kg/s/m², |v| 10 m/s along the inward normal,
Tp 600 K), 403 (gp 0.5, kV 0.5, Tp 350 K), 411 (the 401 record with the injection length δ = 1e-3 m in field 2), 413
(gp 0.5, δ = 2e-3 m, Tp 350 K); drag Stokes (the speed ratio over δ needs a drag law), NoHeat, N = 3, dt = 1e-4, 3
stages, 400 steps.

| Code | rate [kg/s] | release velocity [m/s] | T [K] | first release, every [steps] | releases | M [kg] |
|---|---|---|---|---|---|---|
| 402 | gp A = 3.125e-4 | 10 (along −n) | 600 | 11, 10 | 39 | 3.125e-07 |
| 403 | gp A = 3.125e-4 | kV \|u_g\| = 5 | 350 | 20, 19 | 21 | 5.9375e-07 |
| 411 | κ_ρ ρ u A = 3.863636e-3 | K(1e-3) \|u_g\| = 3.441800724 | 600 | 29, 28 | 14 | 1.081818181818e-05 |
| 413 | gp A = 3.125e-4 | K(2e-3) \|u_g\| = 4.590493943 | 350 | 22, 21 | 19 | 6.5625e-07 |

K is the Stokes speed ratio over δ from rest, −ln(1 − K) − K = δ/(u_g τ_p), τ_p = 1.287184e-03 s (bisection in
`tools/inj_tools.k_stokes`, independent of the solver's march; the values of `infrastructure/inlet-delta`). The
cadence is τ_res/(N + 1), τ_res = (0.0375 − 1e-8)/v at the release speed; the count never binds (the parcels
accelerate toward the gas, they leave the cell sooner than the release speed says; the ballistic count of the oracle,
an upper bound, never exceeds N). The step's offer stays above dt: at most Σφ = 1.54 in a cell, r1 τ_p/(1 + Σφ) =
1.996e-4 s. Checks: I1 the release times, IDs and masses (1e-12), I2 the velocity (1e-11 m/s; 411, 413: 1e-7 m/s, the
march) and temperature, I3 released + pending = the injected mass at every step (1e-12).

I4, the speed ratio of a drawn diameter: deck J with rp = 5e-5 m and a Rosin-Rammler law (x0 = 2 rp = 1e-4 m,
n = 2.5), cell (2, 1) a 411 with δ = 2e-2 m, the other three cells 400; Stokes, N = 3, dt = 1e-4, 400 steps. Each
release draws its diameter from its own stream before `initializePart` computes the ratio, so every row carries
(u_g K(d_p), 0, 0). The oracle gives 9 releases (IDs 1–9 at steps 38, 89, 136, 194, 257, 284, 344, 368, 391) of 9
distinct diameters, d_p/x0 = 0.748, 1.059, 0.960, 1.218, 1.325, 0.522, 1.265, 0.175, 0.418, at 1.499 to 7.744 m/s;
the last three find N own-born in the cell, and the count holds the eighth from step 357 to 367; the offer stays
above dt (at least r1 min τ_p/(1 + Σφ) = 2.89e-4 s, 7.78e-4 s by the cell sums). Checks: each row's d_p =
x0 (−ln u)^(1/n), u the first uniform of its stream (1e-13), its velocity (u_g K(d_p), 0, 0) to 1e-7 m/s, at least
3 rows of 3 distinct diameters.

RED: on a build without the release, no release (I1). The 401 rate on every code (κ_ρ read from the gp column) fails
I3 at step 1; a 411 read
as a 401 (δ taken as kV: 0.01 m/s) releases at none of the 411's steps in 400 (I1); a 413's temperature taken as
kT T_g fails I2 (2.1e5 K). A diameter drawn after `initializePart` leaves the 411's speed ratio over δ the
template's diameter, which is 0: the run stops at the first 411 release (`the speed ratio over delta is not finite`,
parcel diameter 0), in I4's leg and in the leg of the four codes.

Not seen: a 403/413 velocity taken from the face rather than from the injection cell (the gas is uniform); a 413 on a
size law (the same pattern with gp, δ and Tp).

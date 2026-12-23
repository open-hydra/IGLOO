# step-inj-train

The release train of 401 sites on a ballistic box against the release rule (`[IGLOO-BC] parcels-per-cell` N): a
site releases when it holds at most N own-born parcels, has mass pending and `tau_res/(N+1)` has passed since its
last release, `tau_res` = the chord ahead of its point over the speed; the parcel takes the whole pending mass. Decks
built at test time (`tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1`: four 401 cells on face 1), NoDrag,
NoHeat, one thread. The oracle is `tools/inj_tools.release_train` (the rule stepped as stepdrive steps it,
independent of IGLOO); a site's rate is 3.863636363636e-03 kg/s, tau_res 3.749999e-03 s.

| Leg | Deck | N | dt [s] | steps | releases | first step | every | mass [kg] |
|---|---|---|---|---|---|---|---|---|
| A | J | 3 | 3.75e-5 | 1000 | 156 | 26 | 25 | 3.622159090909e-06 |
| B | J | 3 | 1e-4 | 400 | 156 | 11 | 10 | 3.863636363636e-06 |
| E | J | 1 | 3.75e-5 | 1000 | 76 | 51 | 50 | 7.244318181818e-06 |
| G | J, G = 0.5 kg/s/m² in field 10 | 3 | 1e-4 | 400 | 156 | 11 | 10 | 4.024621212121e-06 |
| R | J, Rosin-Rammler (x0 = 2 r_p, n = 2.5) | 3 | 1e-4 | 400 | 156 | 11 | 10 | 3.863636363636e-06 |
| X | J, `particle-format = ascii` | 3 | 1e-4 | 400 | 156 | 11 | 10 | as B |
| L1 | slab `--nz 1` (2 sites) | 3 | 1e-4 | 400 | 78 | 11 | 10 | 7.727272727273e-06 |
| L2 | L1, direction (cos 0.8, 0, sin 0.8) | 3 | 1e-4 | 400 | 56 | 15 | 14 | 1.081818181818e-05 |
| V | J, `stepdrive vary 3 1e-4,6e-5 500 ... 0.25 5` | 3 | 1e-4 at odd steps, 6e-5 at even ones | 500 | 264 | 9 | 6 to 9 | 3.496590909091e-06 (the first) |
| D2 | J, gas order 2 | 3 | 1e-4 | 400 | 156 | 11 | 10 | as B |
| M2 | J, `--families 2` as two materials A and B | 3 | 1e-4 | 400 | 156 each | 11 | 10 | A 5.204081632653e-06, B 2.602040816327e-06 |

V: before the offer of step s the inlets' `mdotGas` and `uGasFace` are f(s) = 1 + 0.25 mod(s - 1, 5) times their
set-up values (`stepdrive vary`): a release's mass is the sum of rate f(s) dt_s over the steps since its site's last
release, the cadence comes from the speed 10 f(s) handed before its offer and the parcel keeps that speed
(`release_train` with the factor). D2: the candidates and the parcels are rated in their dual cells. M2: phase.txt
`A 1`, `B 1` over the two families of `--families 2` (B: field 1 0.3469 against A's 0.6939, radius 2 x 5.945e-6 m,
the Rosin-Rammler law of n = 2.5, density 1000 in its own zone): per material its release record
(`injection-A.bin`, `injection-B.bin`) and exit record against `release_train` at its own rate, IDs from 1, B's
diameters from its streams (family 2), and `injected_totals(m)` (stepdrive's INJM lines) at every step.

Checks: T1 the release record (count, clock, site, ID from 1, the site's point bit for bit, M at 1e-12); T2
velocity, temperature, diameter, particle mass, N = M/m_p; T3 `injected_totals` (stepdrive's INJ lines): released +
pending = the injected mass at every step (1e-12), momentum and energy at release; T4 the exit record and the
parcels' mass = released - exited at every step. R: each diameter is the first draw of the parcel's own stream
(`tools/inj_tools.first_uniform`, splitmix64 as `rngSeedFor` and `rngNext` write it) through the law, to 1e-13 (the
diameters of IDs 1-4: 8.889576421377e-06, 1.258982162144e-05, 1.140860645149e-05, 1.447752504163e-05 m). X: the
text record equals the binary one through `scripts/igloo_particles.py` (`to_tec`), and a run of 5 steps (the first
release at step 11) holds the header alone in both formats. L1, L2: on a mesh of one cell layer the chord ahead runs
against the four lateral faces along the in-plane part of the velocity: L2's tau_res is 5.382464313447e-03 s (the
six faces give 3.485019548472e-03 s, the k-face being met first: 60 releases from step 10, every 9 steps until the
count binds). In leg A the fifth release of a site comes 1e-8 m after its first parcel left the injection cell (the
pinning's offset; 6 orders above the round-off of the positions).

RED: on a build without the release there is no release row (T1: 0 of 156). The pending mass updated before the
release test instead of after it gives a first mass of 26 dt rate (T1); the cadence without the 1/(N+1) gives a
release every
100 steps (T1); a pending mass not reset doubles the second release (T1); `relMass` not advanced fails T3. A rate
without the G term gives G's masses of 3.863636363636e-06 kg (T1, T3). A diameter from the intrinsic stream, or from
a stream seeded by the slot or by `lastID`, fails R's T2 at the first release. The chord over the six faces on one
layer fails L2 (60 releases from step 10, every 9 steps until the count binds). A rate taken once, at the first step,
gives V's first release 2.472727272727e-06 kg (expected 3.496590909091e-06); the pending mass grown by the previous
step's dt gives 3.6125e-06 kg (T1, T3). The released totals booked to material 1 give B's INJM 0 at step 11 (M2); the
release rows of both materials in each file give 312 rows in `injection-A.bin` and `injection-B.bin` (M2).

Not seen: slip at the inlet (kV = 1), several groups of one material (step-inj-sites S4 counts their sites); where
a slab parcel with an out-of-plane velocity leaves the mesh (L2 checks no exit).

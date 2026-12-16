# step-offer-mach

The offer under the drag laws that depend on the Mach number, at slip Mach numbers where their slope along the slip
exceeds the Mach-0 Reynolds factor by 1.8 to 2.3. One parcel at rest (N 1e-6, no load) in a gas moving along x
(`make_box_case.py --rho RHO --ug U --no-inlet`, 600 K, sound speed 491 m/s), NoHeat, gas orders 1 and 2:
Carlson-Hoglund at Mach 0.85 and Re 25 and Henderson at Mach 0.99 and Re 3e4 (RHO 12), Crowe and Hermsen at Mach 8
and Re 0.1 (RHO 0.012). `stepdrive factor` gives F at the parcel's Reynolds and slip Mach numbers; the laws, their
slope and the exact decay of the slip are `../../tools/mach_drag.py`'s (from the drag page of the theory).

Then the population's numbers and Henderson's tiers, at gas order 1 under Henderson:
- two: two parcels in different cells, the first slot (B) at rest at Mach 0.99 and Re 100, the last (A) moving with
  70 % of the gas velocity, Mach 0.297 and Re 3e4: the factor is that of A's Reynolds number and B's slip Mach number
  (4.64; 2.04 at A's own, 2.91 at B's own); the offer is `r1 / (F max_cells a (1 + phi))`.
- two-swap: the same two parcels, A in the first slot and B in the last: the same factor and offer.
- ma11: a slip Mach number of 11 (RHO 0.012, Re 0.1): the offer stops (`exceeds 10.0`).
- tr25, tr150: a gas at 4 K (`--tg 4`, Mach 1.6, Re 10, RHO 12) and the parcel at 100 K and 600 K: Tp/Tg 25 and
  150 take the tiers up to 100 and 1000 (F 2.53 and 5.09 against the first tier's 1.81), with one notice each.
- tr1100: the parcel at 4400 K: the offer stops (`exceeds 1000.0`).
- reread: `stepdrive reread 1 pop5.txt` offers at Tp/Tg 150, replaces the population by one at Tp/Tg 5 (20 K) and
  offers again; fresh5 offers at Tp/Tg 5 in a run of its own.

Checks: F the offer equals `r1 / (F a (1 + phi))` (a the secant drag rate, phi / 8 at gas order 2) to 1e-7, measured
6e-16, in the two-parcel and Tp/Tg legs too; B F is at least the largest slope along the parcel's slip from 0 to its
own (2.56 against 2.53, 4.64 against 4.50, 1.97 against 1.88, 1.96 against 1.87; at Tp/Tg 25 and 150 2.53 against 1.64
and 5.09 against 2.54), and each Tp/Tg leg's tier above the first tier's by 20 %; E one step at the offer (`stepdrive
run p <offer> 1`, p = 1, 2, 3) misses the exact slip by at most the tolerance, measured 0.02 to 0.48 of it; the stops
exit with the error-stop code and the message; S the reread run's first offer is leg tr150's, its second that of the
fresh run at Tp/Tg 5, bit for bit.

RED, the factor of the Mach-0 Reynolds table (1.40, 1.99, 1.02, 1.02): B fails in every leg and one step at its offer
misses the slip by up to 1.87 tolerances (Carlson-Hoglund, 3 stages), 1.05 (Henderson, 1 stage; 2.04 at Tp/Tg 150, 3
stages) and 2.80 (Crowe and Hermsen, 2 stages); the 3-stage step of Crowe and Hermsen at Mach 8 stops (`parcel 1 has
no finite right-hand side`: the stage drives the parcel temperature below zero). The population's slip Mach number
taken from the parcel with the largest Reynolds number, or from the last parcel: the two-parcel offer is 2.27 times
the closed form's. Taken from the first parcel: two passes and the two-swap offer is 2.27 times the closed form's. No
stop above Mach 10: ma11 runs on. Henderson's table up to Tp/Tg 20 alone: F 1.81 at Tp/Tg 150 against the slope 2.54,
no tier notice, tr1100 runs on. A parcel's Tp/Tg written as Tg/Tp: the offers at Tp/Tg 25 and 150 are 1.40 and 2.82
times the closed form's. A tier kept once raised: the reread run's second offer is 0.35 of the fresh run's.

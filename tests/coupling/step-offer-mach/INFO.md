# step-offer-mach

The offer under the drag laws that depend on the Mach number, at slip Mach numbers where their slope along the slip
exceeds the Mach-0 Reynolds factor by 1.8 to 2.3. One parcel at rest (N 1e-6, no load) in a gas moving along x
(`make_box_case.py --rho RHO --ug U --no-inlet`, 600 K, sound speed 491 m/s), NoHeat, gas orders 1 and 2:
Carlson-Hoglund at Mach 0.85 and Re 25 and Henderson at Mach 0.99 and Re 3e4 (RHO 12), Crowe and Hermsen at Mach 8
and Re 0.1 (RHO 0.012). `stepdrive factor` gives F at the parcel's Reynolds and slip Mach numbers; the laws, their
slope and the exact decay of the slip are `../../tools/mach_drag.py`'s (from the drag page of the theory).

Checks: F the offer equals `r1 / (F a (1 + phi))` (a the secant drag rate, phi / 8 at gas order 2) to 1e-7, measured
4e-16; B F is at least the largest slope along the parcel's slip from 0 to its own (2.56 against 2.53, 4.64 against
4.50, 1.97 against 1.88, 1.96 against 1.87); E one step at the offer (`stepdrive run p <offer> 1`, p = 1, 2, 3) misses
the exact slip by at most the tolerance, measured 0.03 to 0.48 of it.

RED, the factor of the Mach-0 Reynolds table (1.40, 1.99, 1.02, 1.02): B fails in every leg and one step at its
offer misses the slip by up to 1.87 tolerances (Carlson-Hoglund, 3 stages), 1.05 (Henderson, 1 stage) and 2.80 (Crowe
and Hermsen, 2 stages); the 3-stage step of Crowe and Hermsen at Mach 8 stops (`parcel 1 has no finite right-hand
side`: the stage drives the parcel temperature below zero).

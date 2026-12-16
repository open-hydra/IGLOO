# step-offer-cap

The cap of r1 per stage count, 0.1, 0.4472, 0.4631 for 1, 2, 3 stages: one step then leaves the parcel enthalpy short
by at most 1 % of the slip kinetic energy (the energy row advances with the stage velocity). Deck A (`../step-deck-a`),
one 20 um parcel (N 2000, u = 1 m/s), Stokes drag, NoHeat, gas order 1, step-tolerance 1e-3, 1e-2 and 0.1:
`stepdrive offer p` for p = 1, 2, 3. Checks: the offer equals `min(cap_p, ((p+1)! eps)^(1/(p+1))) / (a (1 + phi))` to
1e-12; one notice in a run where the cap binds (1e-2: p = 1 and 3; 0.1: every p), none where it does not (1e-3).

RED: without the cap the offers at 1e-2 (p = 1, 3) are 1.41 and 1.51 times the capped ones, at 0.1 4.47, 1.89 and
2.16 times, and no notice is printed.

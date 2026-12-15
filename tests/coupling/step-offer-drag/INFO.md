# step-offer-drag

The drag factor of the offer under laws other than Stokes: the slip rate of a cell times F, the largest `1 + dln(Cd
Re)/dln Re` of the configured law up to the parcels' largest Reynolds number (a table of 200 nodes per decade built at
the first offer). One parcel at rest (N 1e-6, no load) in a gas moving along x (`make_box_case.py --rho 12 --ug U
--no-inlet`, generated at run time), NoHeat, gas order 1: Stokes (Re 10), Schiller-Naumann (Re 10 and 1000), Newton
(Re 1000), Morsi-Alexander (Re 1e5), Carlson-Hoglund and Henderson (Re 933, Mach 0.03); Schiller-Naumann at Re 1000
again at gas order 2, and with Nu = 2 heat on a gas of conductivity 2 W/m/K, where the heat rate binds (about twice
the slip rate times F), at gas orders 1 and 2.

Checks: the offer equals `r1 / (F a (1 + phi))` (1e-12 for Stokes, F = 1; 1e-7 otherwise, the floor measured is
2.5e-10 under Henderson, a few 1e-16 under the other laws; at gas order 2 the load of the interior dual cell is shared
among eight cells, phi / 8 and phi_T / 8); the heat-bound offer equals `r1 / (b (1 + phi_T))` to 1e-12, b = 12 k /
(rho_p c_p d^2): the heat channel takes no factor; one step at the offer (`stepdrive run p <offer> 1`) misses the
slip's exact decay (RK4, 20000 substeps) by at most the tolerance, measured 0.26 to 0.76 of it (Stokes 0.93 to 0.99,
the heat-bound legs 0.03 to 0.16); Morsi-Alexander's factor is the running maximum 2.1514, not its value 2.0309 at Re
1e5; Carlson-Hoglund and Henderson print once that the factor is taken at Mach 0 (Henderson's law transcribed by hand
in `../../tools/step_bound.py`, its subsonic branch); without a parcel the offer is huge and neither the table nor the
notice is made.

RED: without the factor the error of one step is 1.22 to 3.94 times the tolerance; with the law's slope at the
parcel's Reynolds number instead of the running maximum the Morsi-Alexander offer is 5.9 % longer; the factor left out
of the gas-order-2 offer, or applied to the heat channel too, moves those legs' offers by the factor; the Mach-0
notice limited to Carlson-Hoglund leaves Henderson's leg without it; a table built at the first offer, parcels or
none, prints the notice on the empty population.

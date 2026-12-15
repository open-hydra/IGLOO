# step-offer-drag

The drag factor of the offer under laws other than Stokes: the slip rate of a cell times F, the largest
`1 + dln(Cd Re)/dln Re` of the configured law up to the parcels' largest Reynolds number (a table of 200 nodes per
decade built at the first offer). One parcel at rest (N 1e-6, no load) in a gas moving along x (`make_box_case.py
--rho 12 --ug U --no-inlet`, generated at run time), NoHeat, gas order 1: Stokes (Re 10), Schiller-Naumann (Re 10 and
1000), Newton (Re 1000), Morsi-Alexander (Re 1e5), Carlson-Hoglund (Re 933, Mach 0.03).

Checks: the offer equals `r1 / (F a (1 + phi))` (1e-12 for Stokes, F = 1; 1e-7 otherwise: the table's centred
differences in Fortran and Python agree to about 1e-10); one step at the offer (`stepdrive run p <offer> 1`) misses
the slip's exact decay (RK4, 20000 substeps) by at most the tolerance, measured 0.26 to 0.76 of it (Stokes 0.93 to
0.99); Morsi-Alexander's factor is the running maximum 2.1514, not its value 2.0309 at Re 1e5; Carlson-Hoglund prints
once that its factor is taken at Mach 0.

RED: without the factor the error of one step is 1.22 to 3.94 times the tolerance; with the law's slope at the
parcel's Reynolds number instead of the running maximum the Morsi-Alexander offer is 5.9 % longer.

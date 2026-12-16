# step-drag-mach

The step bound's drag factor of the laws that depend on the Mach number (Carlson-Hoglund, Henderson, Crowe, Hermsen):
a table in the Reynolds and slip Mach numbers, read at the parcels' largest of each. Along the slip of a parcel at a
fixed gas state both numbers grow with the slip, and the slope of the drag force is
`1 + dln(Cd Re)/dln w = 2 + dln Cd/dln Re + dln Cd/dln Ma`. `stepdrive factor points.txt` prints `drag_factor` at each
point (an empty population on the box deck of `make_box_case.py --rho 12 --ug 14 --no-inlet`, NoHeat, gas order 1);
`../../tools/mach_drag.py` holds the four laws as the drag page of the theory states them and their slope along the
slip by central differences (relative step 1e-6): the oracle, written from the page, not from `Lib_Drag.f90`.

Points per law (72282): a grid of Re 1e-6 to 1e8 and Ma 0 and 1e-5 to 10, 20 per decade (gamma 1.4, Tp/Tg 1); 30000
random states (Re 1e-6 to 1e8, Ma 0 or 1e-6 to 10, gamma 1 to 5/3, Tp/Tg 0 or 1e-3 to 20, Crowe and Hermsen to 1000);
6000 beside the branch ends (Ma just below 1, around 1.75, Re around 1000); 2000 above the last Reynolds node (Re 1e8
to 1e12).

Checks: B the factor is at least the slope at every point (the largest slope over the factor measured 0.99503 to
0.99525: the 0.5 % margin over the sampled maximum, which alone falls short by up to 0.24 % between nodes,
Carlson-Hoglund on a scan of 100 points per decade); M on the grid the factor never decreases along Re or Ma (with B:
a bound for every parcel with Re and Ma at most the population's largest); C on the grid at gamma 1.4 and Tp/Tg 1 the
factor over the exact running maximum of the slope has median at most 1.01 and worst at most 1.6 (measured medians
1.0050 to 1.0056, worst 1.046 Carlson-Hoglund, 1.345 Henderson at Mach 1, 1.12 Crowe, 1.11 Hermsen; over the slope
itself the worst is 2.36 to 2.95, the running maximum after a peak); X a slip Mach number of 10.5 stops the run
(`exceeds 10.0, the end of the step bound's drag factor table`), 10 does not; N Henderson prints one notice above
Tp/Tg 20 (at 25 and 30), none at 20.

RED: the factor of the Mach-0 Reynolds table (that of the laws without a Mach number) falls short of the slope by up
to 1.83 (Carlson-Hoglund, Re 35, Ma 0.79), 2.32 (Henderson, Ma just below 1), 1.96 (Crowe and Hermsen, Ma 9, Re 3e-4),
and neither stops at Mach 10.5 nor prints the Tp/Tg notice; the slope taken along Re at a fixed Mach number falls
short by 1.60, 2.17, 1.03 and 1.09; the running maximum in Re only decreases along Ma (all four laws) and falls short
by 1.05 (Carlson-Hoglund) and 1.10 (Henderson).

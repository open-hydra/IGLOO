# step-drag-mach

The step bound's drag factor of the laws that depend on the Mach number (Carlson-Hoglund, Henderson, Crowe, Hermsen):
a table in the Reynolds and slip Mach numbers, read at the parcels' largest of each; Henderson's in three tiers of
Tp/Tg (up to 20, 100 and 1000), read at the smallest that holds the parcels' largest Tp/Tg. Along the slip of a
parcel at a fixed gas state both numbers grow with the slip, and the slope of the drag force is
`1 + dln(Cd Re)/dln w = 2 + dln Cd/dln Re + dln Cd/dln Ma`. `stepdrive factor points.txt` prints `drag_factor` at each
point (an empty population on the box deck of `make_box_case.py --rho 12 --ug 14 --no-inlet`, NoHeat, gas order 1);
`../../tools/mach_drag.py` holds the four laws as the drag page of the theory states them and their slope along the
slip by central differences (relative step 1e-6): the oracle, written from the page, not from `Lib_Drag.f90`.

Points per law: a grid of Re 1e-6 to 1e8 and Ma 0 and 1e-5 to 10, 20 per decade (gamma 1.4, Tp/Tg 1; Henderson also
at Tp/Tg 100 and 1000); 30000 random states (Re 1e-6 to 1e8, Ma 0 or 1e-6 to 10, gamma 1 to 5/3, Tp/Tg 0 or 1e-3 to
1000, Crowe and Hermsen to 1e6); 6000 beside the branch ends (Ma just below 1, around 1.75, Re around 1000); 2000
above the last Reynolds node (Re 1e8 to 1e12); 6000 at the box's ends (gamma 1 and 5/3, Tp/Tg at each tier's top, 20,
100 and 1000 (Crowe and Hermsen 20, 1000 and 1e6), and from 1e-9 to 1e-3).

Checks: B the factor is at least the slope at every point (the largest slope over the factor measured 0.99499 to
0.99525: the 0.5 % margin over the sampled maximum, which alone falls short by up to 0.24 % between nodes,
Carlson-Hoglund on a scan of 100 points per decade); M on each grid the factor never decreases along Re or Ma (with
B: a bound for every parcel with Re and Ma at most the population's largest); T the factor at Tp/Tg 20, 20 (1 + 1e-9)
and 100 (1 + 1e-9) is that at 1, 100 and 1000 (the tier is the smallest that holds the point), each tier at least the
one below at every node (the second up to 1.42 times the first tier, the third up to 2.26 times the second); C at
gamma 1.4 the factor over the exact running maximum of the slope has median at most 1.01 and worst at most 1.6 at
Tp/Tg 1 (measured medians 1.0050 to 1.0056, worst 1.046 Carlson-Hoglund, 1.287 Henderson just above Mach 1.75, 1.12
Crowe, 1.11 Hermsen; over the slope itself the worst is 2.32 to 2.95, the running maximum after a peak) and worst at
most 2 at Henderson's Tp/Tg 100 and 1000 (1.62, 1.64; medians 1.0060); S one process asked at Tp/Tg 150, then 5,
gives at 5 the factor of a process asked at 5 alone (at the grid node where the third tier is largest over the
first); X a slip Mach number of 10.5 stops the run (`exceeds 10.0, the end of the step bound's drag factor table`),
10 does not, and under Henderson a Tp/Tg of 1000.5 stops it (`exceeds 1000.0, the end of the step bound's drag factor
tables of Henderson`), 1000 does not; N Henderson prints one notice per tier above the first (`table up to Tp/Tg
100.0` at 25 and 30, `1000.0` at 150 and 300, both when asked at 25, 150, 30, 300), none at 20.

RED: the factor of the Mach-0 Reynolds table (that of the laws without a Mach number) falls short of the slope by up
to 1.83 (Carlson-Hoglund, Re 35, Ma 0.79), 4.61 (Henderson, box ends, gamma 1, Tp/Tg 1000, Re 72, Ma 1.004), 1.97
(Crowe and Hermsen, box ends, gamma 5/3, Ma 9.8, Re 1.6e-6), and stops neither at Mach 10.5 nor at Tp/Tg 1000.5; the
slope taken along Re at a fixed Mach number falls short by 1.60, 3.19, 1.03 and 1.09; the running maximum in Re only
decreases along Ma (all four laws) and falls short by 1.05 (Carlson-Hoglund) and 1.04 (Henderson). Henderson's table
up to Tp/Tg 20 alone falls short by 2.52 (box ends, gamma 1, Tp/Tg 1000, Re 72, Ma 1.004), 1.28 and 2.23 on the grids
at Tp/Tg 100 and 1000, prints no tier notice and runs on at 1000.5; a tier kept once raised gives at Tp/Tg 5 the
third tier's factor (5.78 against 2.01); the second and third tiers built from the first tier's samples fall short by
2.52, as the first tier alone.

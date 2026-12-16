# step-offer-ord2

The offer of `next_step` at gas order 2 against the spectral radius of the coupled linear slip and heat systems of the
parcels and the gas, built with IGLOO's kernels (`../../tools/step_bound.py`: the dual cell's multilinear sampling, a
ghost node as the linear fill `2 u_1 - u_2`, the deposit shared by half-cell volumes) and solved with numpy. 20 um
parcels, Stokes drag, Nu = 2, gas at rest at 600 K; the input is `../step-books-ord2/input.ini` with the leg's gas
order, written into `OUTPUT/<leg>/` with the leg's population.

Legs: nine parcels (N 1e5) around cell (10, 3) of a planar 2-D box generated at run time (`make_box_case.py --ug 0
--no-inlet --nz 1`), 0.55 cells off its centre; 27 around cell (10, 3, 3) of deck A (`../step-deck-a`); eight around
the centre of the dual cell across the 101 face of deck E1 (`../step-events-e1`), four in each block; one parcel in a
dual cell with ghost nodes (an x face, a corner of deck A); eight in the dual cell across the 101 face of deck E1 at
its y = 0 face, made a wall (301) for the leg; those two across the 101 face again with NoHeat, the slip system alone
(every other fixed leg is bound by its heat system); four in the vertex class at the 101 face's y = 0 edge of deck E1
with walls on block 1's y faces only (block 2 stays periodic), whose members carry factors 2 and 1, NoHeat; the same 9
and 27 at gas order 1; twelve random populations anywhere in A and the 2-D box; nine parcels at 5 m/s on deck E1 for
two steps of three stages, with and without an offer inside the first step (`stepdrive reoffer`). Checks: the bound
`r1/offer` equals its closed form to 1e-12 (the largest rate of a parcel loading the cell plus the deposit-weighted
loads over the cell's gas mass, times 2 per axis along which the dual cell holds ghost nodes of a face that is not a
connection); the spectral radius is at most the bound (0.7408, 0.5551, 1.0000, 0.7732, 0.3689 of it on the fixed legs;
0.7439 at the wall; 1.0000 and 0.7502 of the slip system alone); the 27-parcel offer is the same at 1 and 4 threads;
the dual cell the offer keeps for the first stage serves that stage only: an offer inside a step keeps none, and a
step given against it searches (both steps' logs equal those of `run`); in a class whose members carry different
factors each parcel's load takes the factor of the member it lies in (the closed form of the four-parcel leg).

RED: the offer per geometry cell (the gas-order-1 bound at gas order 2) is exceeded by the spectral radius on the 2-D
lattice (1.2865), the 3-D lattice (1.7123) and the corner parcel (2.6354); without the factor 2 per axis of such ghost
nodes on the x-face parcel (1.2697), the corner parcel (2.6354) and 8 of the 12 random populations; without the sum of
the two members of the dual cell across the 101 face on that leg (1.7820); the factor 2 of the wall at the interface
(1.4394); the class summed before the factors (every member's factor on all the class's parcels: the four-parcel leg's
offer 1.432 times shorter); the offer's dual cell kept inside a step, or kept past the first stage (the two-step logs
differ).

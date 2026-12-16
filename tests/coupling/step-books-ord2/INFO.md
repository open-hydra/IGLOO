# step-books-ord2

The books at gas order 2 (the same check as `step-books`) on deck E1 (`../step-events-e1/INPUT`: two blocks of 30 x 5 x 5
cells joined by 101 at x = 0.075, gas at rest at 600 K), frozen: the driver `support/stepdrive.f90` hands no gas back.
Two 20 um parcels a quarter cell off the cell centres, so that each one's dual cell covers eight geometry cells:
D (N 2000) at x = 0.029 in block 1, cells (1, 12-13, 3-4, 3-4), and I (N 500) at x = 0.074, whose dual cell straddles
the 101 face, cells (1, 30, 3-4, 3-4) and (2, 1, 3-4, 3-4); neither leaves its dual cell in the 10 steps.

Checks: the books to 1e-12 (2e-16 to 4.5e-16 measured); every other cell holds 0 in the last stage's source; each of
the sixteen cells holds an eighth of its parcel's drag at the last stage's input state (relative 2e-15).

RED: the deposit one dual cell off in j: the books still close, cells outside the sixteen hold deposits and eight of
them hold none. Without `combineInterfaceDual`: the books fail by 2.4e-2 (block 1's half of I's dual cell never
reaches block 2), the four cells of block 2 hold nothing.

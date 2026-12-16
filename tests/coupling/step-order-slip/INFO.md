# step-order-slip

The order, slip: one 20 um parcel at u = 1 m/s and T = T_g in a gas at rest (Stokes drag), `stepdrive run p dt N` for p = 1, 2, 3 and dt = 1e-4, 5e-5, 2.5e-5 s up to t = 1e-3 s: u_x equals the exact discrete factor A_p(dt/tau)^N (A_p the order-p Taylor polynomial of exp(-z)) to 1e-12, and its error against exp(-t/tau) falls by 2, 4, 8 at each halving. Deck A (`../step-deck-a`: box 0.15 x 0.05 x 0.05 m, 60 x 5 x 5 cells, gas at rest at 600 K), frozen: the driver `support/stepdrive.f90` hands no gas back.

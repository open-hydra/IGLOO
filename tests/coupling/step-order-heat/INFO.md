# step-order-heat

The order, heat (the same check as `step-order-slip`): parcel 1 at zero slip (T - T_g on its exact discrete factor, Nu = 2), parcel 2 with slip 5 m/s and heat together (u_x on its exact factor; T on the orders only: its kinetic energy rides in E, so T has no exact factor). Deck A (`../step-deck-a`: box 0.15 x 0.05 x 0.05 m, 60 x 5 x 5 cells, gas at rest at 600 K), frozen: the driver `support/stepdrive.f90` hands no gas back.

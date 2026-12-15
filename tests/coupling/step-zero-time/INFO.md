# step-zero-time

A parcel at time 0 is live: read from the text, and from a binary slot of time 0, it is advanced at step 1 (u_x = 1 - dt/tau) and written back live; both runs write the same population bytes. Deck A (`../step-deck-a`: box 0.15 x 0.05 x 0.05 m, 60 x 5 x 5 cells, gas at rest at 600 K), frozen: the driver `support/stepdrive.f90` hands no gas back.

# step-books

Gate b: three parcels in two cells, `run p 1e-4 10`, p = 1, 2, 3: the parcels' totals (`parcel_totals`) plus the gas's books kept by the driver with the same rows from `gas_rate` conserve momentum and energy to 1e-12; the parcels' mass is constant; at gas order 1 the last stage's source is zero outside the two cells and its sign and value are the parcels' drag. Deck A (`../step-deck-a`: box 0.15 x 0.05 x 0.05 m, 60 x 5 x 5 cells, gas at rest at 600 K), frozen: the driver `support/stepdrive.f90` hands no gas back.

# step-radiation

A time-accurate run with a radiating material (`[IGLOO-Phase] emissivity = 0.8`): the offer bounds the heat rate
with the radiation linearised at max(T_g, T_p)^3, the stage integrates the exact grey-body exchange with the cell's
gas temperature, and the parcels give the gas what they take. Deck A (`../step-deck-a`, gas at rest at 600 K), two
parcels at 300 K and 1 m/s, one per cell: 1 mm (N 1e-3) in (1,10,3,3) and 0.5 mm (N 1e-2) in (1,10,4,3), so that
the offer is heat-bound with the radiation and drag-bound without it; Stokes drag, Nu = 2.

- O: `stepdrive offer 1` against r1 / max over the cells of max(a (1 + phi), a_T (1 + phi_T)), to 1e-12
  (9.4907e-2; 1.0115e-1 without the radiation).
- T: one 1-stage step of 1e-2 s, each parcel's T against T0 + (dt Q/m - dt^2 |a|^2/2)/c_p, to 1e-12; the
  radiation's share of T is 3.0e-4 and 6.0e-4.
- B: the books of momentum and energy of gas + parcels over 10 steps of 1e-4 s, p = 1, 2, 3, to 1e-12.

RED: the radiation dropped from the offer (`parcelRates`): O fails (the offer 1.0115e-1), T and B pass. The
radiation dropped from the stage (`setup_particleODE` without it): T fails (rel 3.0e-4, 6.0e-4), O and B pass. The
books alone see neither.

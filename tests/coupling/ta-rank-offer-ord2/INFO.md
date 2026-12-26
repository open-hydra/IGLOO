# ta-rank-offer-ord2

`ta-rank-offer` at gas order 2 (`coupling/ta-rank-offer/INFO.md`): the offer of a cell is the largest rate of its
dual cells plus their rate sums, each dual cell's maximum and sum over every parcel it holds, on every rank.

Deck: as `ta-rank-offer`, gas order 2; `pop.txt`: a 7 µm parcel at x = 73.1 mm (block 1, rank 0; its dual cell the
node at 72.5 mm; 1e4 drops: the sum), a 5 µm parcel at 75.75 mm (block 2, rank 1; its dual cell the joint node: the
largest single rate) and the fast hot parcel at 113.7 mm (block 2). Block 1's last cells see both dual cells and bind
the offer; block 2's first cells see only the joint's.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| pop, books, offer, TAU, src | as `ta-rank-offer` | the 1-rank run | as `ta-rank-offer`, `m = n_p + 19` for the offer |
| X | 1-rank runs: the offer with all parcels shorter than with the two small ones alone and than with the fast one alone; with the two shorter than with rank 0's alone | — | strict |

Measured: the offer at 2 and 4 ranks equals the 1-rank offer (0.000 of the bound), the books within 0.345 of the
bound, TAU 7.4631229008817086E-003 on every rank count. X, step 1: all parcels 2.086258e-05 s, the two small ones
4.110950e-05 s, the fast one 4.507872e-04 s, rank 0's parcel alone 8.048834e-05 s.

RED (each a build of its own): the cell sums not reduced over the ranks: every step's offer differs by 8.0e-6
relative; the cell maxima not reduced: every step's offer differs by 1.1e-3 relative (rank 0's binding cell takes
its own parcel's rate for the joint dual cell, not rank 1's larger one); the offer's minimum over the ranks removed:
at 4 ranks rank 0, which holds no parcel, prints its own offer, and every step's offer differs from the 1-rank one
(relative difference inf).

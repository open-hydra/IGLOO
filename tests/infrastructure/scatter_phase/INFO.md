# INFO — scatter_phase (a breakup child's scatter-marker phase)

A parcel's scatter markers start from its phase φ_p. A breakup child's is `childPhase(ID)`: the top 53 bits of
splitmix64's finalizer of its ID, over 2^53 (`IGLOO_Lib_Statistics`). Every other parcel's is frac(ID·φ), φ the
fractional part of the golden ratio. On the children's banded IDs that rule clusters: the first children of
consecutive parents lie 1000 apart, so their phases step by frac(1000 φ) = 0.034, and above 2^53 a double holds no
fraction of ID·φ.

## Tests (`test_scatter_phase.f90`, ctest `test_scatter_phase`, labels `unit;infrastructure;breakup`)

Three sets of child IDs: A, the first child of each of 25 generation-1 parcels (n0 = 25); B, the first
generation-4 descendants of 1000 pinned parcels (n0 = 9 000 000), every ID above 2^53; C, the 1000 children of
parcel 26. In each set every phase is distinct and in [0, 1), the mean lies within 4/√(12N) of 1/2 (four standard
deviations of the mean of N uniform draws), and the Kolmogorov–Smirnov distance from the uniform law is
D_N ≤ 1.95/√N (its bound at 0.1 %).

## Measured

A: mean 0.52574, D_N 0.14574 (bounds 0.23094 and 0.39000). B: 0.49336 and 0.02351; C: 0.49299 and 0.02118 (bounds
0.03651 and 0.06166).

## Falsification

The golden-ratio phase frac(ID·φ) on the children: A fails (mean 0.78360, D_N 0.64860) and B fails (one phase for
its 1000 IDs, D_N 1); C passes (D_N 0.00175).

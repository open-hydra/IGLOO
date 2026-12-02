# inlet-delta-u0 — a 411 inlet in a gas at rest

**Purpose.** A 411 (413) cell whose reference gas speed (411: of the face, 413: of the injection cell) is 0 or not
finite gives its parcels the speed ratio 1 without a march over δ (the limit U → 0⁺, where the relaxation length Uτ
vanishes), and the run log counts those parcels once per sweep. Here the gas is at rest, on the face as in the cell:
the parcels start at the gas speed, 0, and the count is pinned.

**Fixture.** `make_fixture.py`: a 2×2×2 box (`tools/make_box_case.py --nx 2 --ny 2 --nz 2 --ug 0`), its four inlet
records coded 411 with δ = 1.0e-3 m; `phase.txt`, `properties.dat` the shared ones; Stokes drag, `time-end` 1 ms,
one parcel per cell.

**Gates** (`check.py`).
- U1 the line ` [IGLOO] 4 parcel(s) of a 411/413 inlet given the speed ratio 1, no march over delta: the reference
  gas speed (411: of the face, 413: of the injection cell) is 0 or not finite` once.
- U2 the setup line `[IGLOO] injection length delta (codes 411/413) on 4 inlet cells` once.
- U3 four trajectories, each first row at x = 0 with u = v = w = 0.

**RED.** A solver that does not count these parcels: U1 fails (no line). The speed itself cannot tell the ratio
apart here (any ratio times a gas speed of 0 is 0): U3 pins only that nothing else moves the parcel at injection.
A non-finite gas speed takes the same branch; it is not run, because its parcel state is non-finite by
construction (as a 401's with kV = 1 on that gas) and the e2e harness's `check_finite.py` refuses such output.

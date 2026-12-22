# step-inj-offer

A release enters the offer of the step that makes it (`next_step` rates it after the live slots as the parcel it
makes, in its cell), and a `next_step` made while a step is begun makes none. Deck J of step-inj-train, Stokes drag
at zero slip, NoHeat, N = 3, 3 stages, step-tolerance 1e-3, dt = 3.75e-5 (releases at steps 26 and 51).

| Leg | Expected |
|---|---|
| K1 (gas order 1) | offers of steps 1-25 huge (an empty domain); steps 26, 27: r1 tau_p/(1 + phi) = 4.488292874987e-04 s; step 51: r1 tau_p/(1 + 2 phi) = 4.028648423934e-04 s, to 1e-12 |
| K2 (gas order 2) | steps 1-25 huge, step 26 finite |
| K3 (`reoffer 3 1e-3 4`, NoDrag) | step 2 given against an offer made after stage 1 of step 1: the release due at step 2 comes at step 3, the next offer between steps: clock 2e-3 s, M = 2e-3 rate (8 rows in 4 steps) |
| K5 (gas order 2, deck D) | steps 26 and 27: the closed form of the dual sums, = 4.488292874987e-04 s here (both candidates in the dual cell (1, 2, 2)), to 1e-12 |
| K6 (gas order 2, deck D at kV = 0.5, one stage, dt = 2e-5) | the first release step (95): the gas source -2 M (u_g - v)/tau_p = -5.643043253885e-02 N to 1e-10, a quarter of it in each geometry cell (1, 1, j, k) of the dual cell (1, 2, 2), to 1e-12 |
| K4 (`reoffer2 3 1e-3 4`, NoDrag) | K3's step 2, then step 3 given against an offer made inside step 2 between `Shared_Step_Begin` and its first stage: no release there either; one row per site at step 4, clock 3e-3 s, M = 3e-3 rate (4 rows) |

Deck D: deck J with `[IGLOO-BC] ds = 1.0` (cm): the pinning lays its points on a hexagonal lattice anchored at cell
(1, 1)'s centre, so the first points of the cells (m, 1) lie on dual-cell faces (z = 0.0125 m, the row of the
anchor; at a tie the dual cell is the one the velocity points into, a rule this case does not rely on). Those cells
take a quarter of kV and release after the run; the sites of the cells (1, 2) and (2, 2) release at their first
points (0.0225, 0.02982) and (0.0325, 0.02982), off the dual-cell faces by 1e-2 and 5e-3 m in y, 7.7e-3 m in z (the
check refuses a point within 1e-6 m of one): x = 1e-8 is in the dual layer 1, y above cell (1, 2)'s centre and below
cell (2, 2)'s, z below their centre, so both are in the dual cell (1, 2, 2). The closed form (`dual_model`): per dual
cell the largest 1/tau_p of its parcels and the sum of M/tau_p, times 2 per axis on the ghost ring; per cell the
largest of its eight dual cells plus, over its octants, V/8 over the dual cell's in-domain volume times that sum,
over rho_g V; the offer r1 over the largest cell rate. K6's source is the parcels' first stage, deposited in the dual
cell `next_step` located (`igas`) and shared by the geometry cells' octants.

K3 and K4: at every step released + pending = the injected mass and the parcels' mass = released (no mass lost).
r1 = (4! 1e-3)^(1/4) = 0.3935979342531, tau_p = 2950 d^2/(18 mu) = 1.287184243827e-03 s (d = 1.189e-5 m),
phi = M/(rho_g V_cell) = 0.1287878787879, M = 25 dt rate. A Stokes parcel's rates are 1/tau_p and phi/tau_p
(`parcelRates`); the cell's bound is their sum (`next_step`, gas order 1).

RED: on a build without the release every offer is huge (no release): K1 and K2 fail at step 26. A release rated
outside the cell sums leaves
step 26 huge and gives r1 tau_p/(1 + phi) at step 51 in place of r1 tau_p/(1 + 2 phi) (K1). A `Shared_Step_Begin`
that makes the releases due at its own clock whatever the offer held makes the step-2 release at clock 1e-3 (K3). A
`next_step` that builds releases whenever no stage is under way (the stage counter alone, not the begun step) builds
them inside step 2 at clock 1e-3, and step 3 makes them with a parcel time of 1e-3 s and M = 2e-3 rate (K4: 8 rows,
the first at 1e-3 s). A candidate summed in its geometry cell's slot instead of its dual cell gives K5's offer
3.832410535089e-04 s (r1 tau_p/(1 + 2.5 phi)); a candidate's `igas` set to its geometry cell's indices puts K6's
source 0.375, 0.375, 0.125, 0.125 in the four cells. A candidate's `igas` left 0 is not seen, and cannot be: the
first stage locates the dual cell again from the same position and velocity (`stageParcel`), the same one.

Not seen: the heat channel of a release (NoHeat), K2's value at gas order 2 (deck J's points sit on dual-cell faces:
K5 takes points off them), a `next_step` after a stage that builds releases (at
step 1 of K3 it rates them at that step's clock, where none is due, so its offer is the one the rule gives).

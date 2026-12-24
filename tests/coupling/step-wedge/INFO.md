# step-wedge

The shared step on an axisymmetric wedge: a stage state the step carries past a k-plane is turned back into the
sector about the axis, position and velocity, by as many sectors as it swept; the rates of a stage are taken there and
turned back to the parcel's own azimuth; what the gas receives is turned to the meridian plane; each step's end is
turned into the sector, its momentum with it; `parcel_totals` sums the momenta turned to the meridian plane.

Deck: `INPUT` is `standard/swirl-wedge`'s (`tools/make_wedge_case.py`: a wedge of 1 degree, x in [0, 2], r in
[0.19, 0.99], 200 x 40 cells; U = 1, V = 0, W = Ω y_c, Ω = 0.2 rad/s), gas order 2 (the meridian field at the parcel's
(x, r), its velocity turned to the parcel's azimuth: the gas there is (U, −Ω z, Ω y) exactly), Stokes drag
(τ = ρ_p d²/(18 μ) = 2 s), no heat, step-tolerance 5e-3 (the offer r1 τ_p/(1 + φ) stays above 0.16 s at one stage).
Three parcels of N = 1, d = 0.6 mm, at x0 = 0.105 + 0.137 dx (off the dual-node lines): P1 at r 0.5 + 0.137 dr with
v (0.9, 0, 0.1), P2 there with v (0.9, 0.05, 0), P3 at r 0.3 + 0.137 dr and azimuth 0.3 δ with v (0.9, 0, 0.12)
turned with it. Over 1 s P1 sweeps 11 sectors, P3 20, folded at 11 and 19 step ends (dt 0.05; one of P3's folds
turns 2 sectors).

Checks (`check.py`): R each parcel against `tools/wedge_tools.replica` (the rows on the exact gas, each step's end
turned into the sector; x and v to 1e-12) and the STEP momentum and BOOK lines against the replica's (1e-12 of M|v0|);
B-axial and B-energy the axial momentum and the energy of parcels + gas (STEP + BOOK) conserved at every step to 1e-12
(of M|v0|, of E0); B-radial and B-azimuthal the radial and the azimuthal momentum of parcels + gas drift, in the
meridian frame, by the exact motion's inertial integrals ∫Σ M w²/r dt and −∫Σ M v_r w/r dt at t = 1 s
(`wedge_tools.inertial`, 1.164e-8 and −1.768e-9 kg m/s), within twice the replica's Richardson estimate of its own
step error at dt 0.05 + 1e-12 of M|v0|; B-angular the angular momentum about the axis, Σ (x × M v)_x of the parcels +
the gas's Σ r_c q_θ kept with the books' rows (the ANG lines), closes at every step to the replica's error of that
invariant under the rows (1.5e-15 to 1.6e-15 at 3 and 2 stages) within the bound Σ b_k dt M |a_θ| Δr_k of a deposit
placed in the dual cell's geometry cells, not at the parcel's radius (1.95e-10 to 1.97e-10 kg m²/s); S every end
azimuth inside the sector; D the last stage's source summed over the cells is the replica's last deposit, in the
geometry cells of each parcel's dual cell only; O the error at t = 1 s against the exact motion (ζ = y + i z solves
ζ'' + ζ'/τ − iΩζ/τ = 0), ratios 2, 4, 8 at 1, 2, 3 stages for dt 0.05, 0.025, 0.0125.

RED, each defect planted in the code at 1, 2 and 3 stages, and the claims that fail:
- a stage state mirrored about the k-plane in place of the lookup's turn: one stage has no lookup (nothing moves); at
  2 and 3 stages R (x 2.49e-3 and 2.95e-3 m, v 1.96e-2 and 1.89e-2 m/s), O, D, B-radial (6.4e3 and 1.5e5 times its
  tolerance), B-azimuthal (4.7e4, 1.8e6 times), B-angular (60 and 52 times its bound);
- the end-of-step turn of the position alone: at every stage count R (x 1.66e-2 to 1.68e-2 m), O, D, B-radial (263
  to 9.3e5 times), B-azimuthal (42 to 1.4e5 times), B-angular (1.01 to 1.12 times);
- no end-of-step turn: R (x 0.109 m) and S (end azimuths up to 0.348 rad, P3's; P1's 0.197) at every stage count;
- the deposit turned about the axis by +θ of the lookup state in place of −θ: R (BOOK 2.1e-4, 1.5e-4, 8.2e-5 of
  M|v0|) and D at every stage count; B-radial and B-azimuthal at 2 stages (61 and 3.5 times) and 3 (313 and 906
  times); at one stage B-radial and B-azimuthal at 0.16 and 0.58 of their tolerance;
- the deposit folded but left Cartesian: R (BOOK 1.0e-4, 7.6e-5, 4.1e-5 of M|v0|) and D at every stage count;
  B-radial and B-azimuthal at 2 stages (30 and 2.0 times) and 3 (162 and 450 times);
- `parcel_totals` without the turn: R at every stage count (STEP 1.41e-3 to 1.49e-3 of M|v0|), B-azimuthal at every
  stage count (1.5, 96, 3.9e3 times), B-radial at 2 and 3 (10 and 241 times; 0.59 of it at one stage);
- every stage depositing the step start's rate: the same rows at one stage; at 2 and 3 R (BOOK 1.6e-3 of M|v0|), D,
  B-axial (1.6e-3 of M|v0|), B-energy (1.0e-9 of E0), B-radial (218 and 5.1e3 times), B-azimuthal (6.3 and 240 times);
- no energy deposit: B-energy (9.4e-8 to 9.5e-8 of E0) and D's energy column at every stage count (R compares momenta).

Which claim catches what no other does: R catches every defect but the missing energy deposit, which B-energy and D's
energy column catch. B-radial, B-azimuthal, B-angular, B-axial, S and O catch nothing R does not on these defects; they
are kept as the checks that do not share the replica's model (the inertial integrals, the conservation of axial and
angular momentum, the fold's post-condition, the order against the exact motion): a defect the replica shares with the
code (its frame, its turn) passes R and not them. B-angular's value depends on how a dual cell's deposit is shared among
its geometry cells (by subVol/dualW, `finalizeSRC`): the fix closes at 0.18 to 0.21 of the bound, the +θ deposit at 0.21
to 0.26 and the Cartesian one at 0.20 to 0.23, below the bound, so B-angular catches neither.

What it cannot see: a stage that needs a mirror and a turn in one lookup (a symmetry plane (300) off the axis plane:
`step-wedge-wall` L); one stage (p = 1) has no lookup, so its legs do not see the stage turn, nor the deposit's turn in
B-radial and B-azimuthal (the drift's own step error at one stage, 4.4e-11, is wider than that effect); the angular
book's bound is wider than the effect of a deposit turned the wrong way (see above); heat (NoHeat).

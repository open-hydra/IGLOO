# step-wedge-offer

The drag time of the offer on an axisymmetric wedge: `parcelRates` compares the parcel's velocity with its cell's
gas velocity turned to the parcel's azimuth (the cell value is the meridian plane's). Deck: `standard/swirl-wedge`'s,
Schiller-Naumann drag (its drag time depends on the slip; Stokes' does not), no heat. One parcel of N = 1,
d = 0.6 mm, at x 0.105 + 0.137 dx, r 0.5 + 0.137 dr (cell row 16, W = Ω y_c(16)), azimuth θ_p, moving with
v = R(θ_p) (1.05, 0, Ω r).

Checks: F0, F1, F2 `stepdrive offer 1` at θ_p = 0, 0.4 δ, −0.45 δ: TAU = 1.610954563028619 s, the Schiller-Naumann
drag time at the slip |v − R(θ_p) g_cell| (`tools/wedge_tools.tau_sn`, computed by the check), to 1e-12 relative; the
meridian gas against the parcel's velocity gives 1.6109334678 s at 0.4 δ (1.3e-5) and 1.6109278650 s at −0.45 δ
(1.7e-5). F3 `stepdrive midrates 2 0.05` from θ_p = 0.4 δ: after stage 1 the parcel's state lies one sector away;
the drag time inside the step is that of the state turned into the sector, on the gas of its cell (row 16, x cell 16)
turned to its azimuth: 1.617651049490789 s (1e-12); the gas turned to the unturned azimuth gives 1.6173541206 s
(1.8e-4).

RED, each defect planted in the code: the cell's gas not turned fails F1, F2 and F3; the stage's rates taken at the
parcel's own position (not the turned state's) fail F3.

What it cannot see: the offer's other rates (heat: NoHeat), a parcel whose cell changes with the turn (row 16 holds
the state on both sides).

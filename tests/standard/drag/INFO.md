# INFO — drag

Verifies the per-particle momentum ODE under various drag closures, using the
production RHS + production integrator path. The drag tests are driven through
`Run_ODESolver` (L1, exact-solution correctness) and through the external
`SDIRK4` directly at constant step (L2, tableau order).

Citation tags resolve in [../../REFERENCES.md](../../REFERENCES.md).

## Tests

| id | mode | source | doi | locus | compared | settings_provenance | status |
|---|---|---|---|---|---|---|---|
| A1 | analytic | `[CGW78]` | ISBN 0-12-176950-X | Stokes drag closure (`Cd=24/Re`); exponential relaxation `v(t)=u_g+(v₀−u_g)·exp(−t/τ_p)`, `τ_p=ρ_p d²/(18μ_g)`; position also closed-form | `vx,x,T: relL∞` (L1, adaptive) | constant gas, single particle (ρ_p=1000, d=50µm, µ=1.8e-5), Tg=Tp (Qdot=0), drag-only | **PASS** (2.7e-13 < 1e-6) |
| AO | analytic | `[CGW78]` | ISBN 0-12-176950-X | order-of-accuracy on the LINEAR Stokes RHS, fixed-step SDIRK4 (γ=4/15) | `p_obs ≈ 4 ± 0.3` over Δt/τ={0.4,0.2,0.1} | tend=2τ_p, fixed-step direct SDIRK4, tight Newton (WORK4=1e-13) | **PASS** (err 3.5e-5→1.2e-7, p=4.12/4.07) |
| A3 | analytic | `[SN33]` | (see [SN33]) | Schiller–Naumann `Cd=(24/Re)(1+0.15 Re^0.687)`; reference = self-contained RK4 of same closure (`verif_oracle::rk4_ref`, 2e5 substeps) | `vx,x vs RK4 oracle: relL∞` (L1) | initial Re≈33, constant gas, Tg=Tp | **PASS** (7.3e-11 < 1e-6) |
| A4′ | analytic | derived | n/a | zero slip (gas vel = particle vel) ⇒ F_drag≡0 ⇒ straight-line constant velocity | `x−x₀−v₀t, v−v₀: relL∞` | gas state set so slip≡0; drag-only | **PASS** (1.4e-17) |
| A4 | analytic | derived | n/a | ballistic parabola: `drag = NoDrag`, `heat-transfer = NoHeat`, body acceleration g = (3, −9.81, 0.5) m/s² through the driver's `accel` ⇒ x = x₀ + v₀t + ½gt², v = v₀ + gt; SDIRK4's order conditions (Σb = 1, Σbc = ½) make it exact on the quadratic, so only roundoff remains | `x, v: relL∞` over 1000 fixed steps of 1 ms (one step per driver call), T unchanged | x₀ = (0.1, 0.2, 0.3) m, v₀ = (1, 2, −0.5) m/s, tolerance 1e-12 | **PASS** (7.3e-15). RED with half the body acceleration in `rhsStandard`: 0.63 |
| E6a | analytic | `[CGW78]` + derived | ISBN 0-12-176950-X | Stokes drag in the linear gas field u_g = G(x − x_c) + u₀, G = diag(100, −20, 200) s⁻¹, set at the 8 nodes of the unit cube and sampled by production's trilinear map (`nodes`, `verts` of the driver: gas-order 2, warm-started Newton); per axis X'' + X'/τ − (g/τ)X = 0 about the zero x* of u_g, X = A e^{λ₊t} + B e^{λ₋t}, λ± = (−1 ± √(1 + 4gτ))/(2τ) | `x`, `v`: relL∞ each at 10 end times (adaptive, rtol = atol = 1e-10); `p_obs ≈ 4 ± 0.3` over Δt/τ = {0.4, 0.2, 0.1} (fixed step) | x₀ = (0.51, 0.8, 0.495) m, v₀ = 0, u₀ = (0.3, −0.2, 0.1) m/s, x_c the cell centre, t ≤ 2τ (the parcel stays 0.20 m inside the cell); `NoHeat`; tolerances 10× the floors (x 3.2e-10, v 6.3e-9) | **PASS** (x 3.1e-11, v 6.3e-10; p = 3.890/3.954). RED with the sampler's Newton stopped at the absolute residual 1e-5 m (a warm start within 1e-5 m accepted without a step): x 1.1e-6, v 2.8e-5, p = −1.13/2.84 |
| E6b | analytic | `[CGW78]` + derived | ISBN 0-12-176950-X | E6a's field on a distorted cell: vertex 7 moved 0.1 m (10 % of the edge) along (1, 1, 1); the nodes carry the linear field at their positions, so the trilinear map reproduces it exactly at the converged local coordinates and any error is the inverse map's | as E6a | as E6a | **PASS** (x 2.6e-11, v 5.2e-10; p = 3.890/3.954). RED as E6a: x 1.1e-6, v 2.9e-5, p = −1.04/2.86 |

### test_injection_ratio — the speed ratio over an injection length

`Lib_Drag::injectionSpeedRatio`, which gives a 411/413 inlet's parcel its speed: the ratio K = v/U a particle
released at rest reaches over the length δ in a gas at the constant speed U, under the production `drag` (Re, slip
Mach, γ, T_p/T_g), marched in W = −ln(1 − v/U) by composite Simpson (panels of 0.05) with 60 bisection steps in the
crossing panel, K = 1 past W = 40. The closed form is solved in the test by bisection on K, independent of the march.

| id | mode | source | doi | locus | compared | settings_provenance | status |
|---|---|---|---|---|---|---|---|
| IR1a | analytic | `[CGW78]` | ISBN 0-12-176950-X | Stokes law from rest over δ: −ln(1 − K) − K = δ/(Uτ), τ = ρ_p d²/(18μ) | `K: max abs` over d = 1, 3, 10, 30, 100, 300, 750 µm × δ = 1e-6, 1e-4, 5e-4, 2e-3, 2.3e-2 m | U = 3.87 m/s, μ = 1e-4, ρ_p = 2700, ρ_g = 1; tolerance 1e-8 (the march's quadrature and bisection) | **PASS** (1.8e-9) |
| IR1b | analytic | `[CGW78]` | ISBN 0-12-176950-X | the laws with a Stokes limit that read Re only (Schlichting, Schiller–Naumann, Chang, Wen–Yu, Putnam, Clift–Gauvin, Morsi–Alexander) in creeping flow against the same closed form | `K: max abs` over δ = 0.1, 1, 3 Uτ | d = 1 µm, U = 1e-3 m/s, ρ_g = 1, μ = 1e-4, 300 K air: Re(U) = 1e-5 ≤ 1e-4 and Ma(U) = 2.9e-6 ≤ 1e-5 asserted; tolerance 1e-3 | **PASS** (1.0e-5) |
| IR1c | analytic | `[CGW78]` | ISBN 0-12-176950-X | the compressible laws (Carlson–Hoglund, Henderson, Crowe, Hermsen) in creeping continuum flow | as IR1b | d = 100 µm, U = 1e-7 m/s, ρ_g = 100: Re(U) = 1e-5, Ma(U) = 2.9e-10, Ma/Re = 2.9e-5 ≤ 1e-4 asserted (their rarefaction terms grow with Ma/Re); tolerance 1e-3 | **PASS** (2.0e-5) |
| IR2 | limit | derived | n/a | a 1 µm particle over δ = 1 mm reaches the gas speed | `1 − K` (worst over laws 2–13, U = 1, 4, 20 m/s) | ρ_g = 6, μ = 9e-5, T = 3400 K, γ = 1.2, R = 300 (a motor chamber), ρ_p = 2700; K > 0.999 | **PASS** (1 − K ≤ 1.3e-13) |
| IR3 | limit | derived | n/a | K non-increasing in d at fixed δ | the largest rise of K between neighbouring d = 1 … 400 µm (must be ≤ 0) and K(1 µm) − K(400 µm) > 0.1, every law 1–13 | δ = 1 mm, U = 4 m/s, the IR2 gas | **PASS** (rise 0; K(1 µm) − K(400 µm) ≥ 0.58, Newton the smallest) |
| IR4 | limit | derived | n/a | δ → 0 gives K → 0 | K at δ = 1e-3 … 1e-13 m strictly decreasing, K(1e-13 m) < 1e-3 | d = 100 µm, Stokes and Henderson, the IR2 gas | **PASS** (K(1e-13 m) = 1.7e-6 Stokes, 2.7e-6 Henderson) |
| IR5 | contract | derived | n/a | K = 1 without a march for U = 0, U < 0, U NaN or infinite (the limit U → 0⁺); no ratio (−1, the caller stops) for δ = 0, δ < 0, δ NaN, NoDrag (C_d = 0) and a zero gas viscosity (no finite relaxation time); a regular input gives 0 < K < 1 | the count of K ≠ 1 (bad U) or ≠ −1 (no ratio) | d = 50 µm, the IR2 gas | **PASS** (0) |
| IR6 | contract | derived | n/a | the routine holds no state and draws no random number: an OpenMP loop gives the serial bits and the random seed is unchanged | the count of differing K over 520 cases (laws 1–13, d 1–400 µm, δ 1e-5–2.3e-2 m) | the IR2 gas, T_p = 2300 K | **PASS** (0) |
| IR7 | reference | derived | n/a | Henderson's law (11) through the production `drag`: K in a grain-port gas against an independent double-precision reference, a Python transcription of `Lib_Drag`'s Henderson law (slip Mach w/√(γ R T_g), T_r = T_p/T_g) driving the same march (W = −ln(1 − v/U), Simpson panels of 0.05, 60 bisection steps) | `K: max relative` over d = 1, 10, 30, 100, 300, 750 µm × δ = 5e-3, 2.3e-2 m (e.g. 100 µm, 2.3e-2 m → 0.732150117241; 300 µm, 5e-3 m → 0.207810804361) | U = 3.87 m/s, ρ_g = 3.06, μ = 1e-4, T_g = T_p = 3388 K, γ = 1.2, R = 410.4, ρ_p = 2700; tolerance 1e-9 relative (the reference printed to 12 decimals). RED: γ 1.4 4.8e-6, ρ_p 2950 4.1e-2, Carlson–Hoglund 1.0e-2; T_p/T_g does not show at this slip Mach (Henderson's T_r term is damped by exp(−0.247 Re/(Ma √(γ/2)))) | **PASS** (2.6e-12) |

## Gated elsewhere

| id | mode | reason |
|---|---|---|
| A2 (terminal velocity) | — | `standard/body-force` gates the terminal drift under a body acceleration end to end. |

## Notes

- L1 (`Run_ODESolver` adaptive at production-like `RTOL/ATOL`) is the
  faithful-end-to-end gate; L2 (external `SDIRK4` forced-constant-step in the
  non-stiff regime `Δt/τ ≈ 0.05–0.5`) is the tableau gate (`p_obs ≈ 4 ± 0.3`).
- For A3 the test does **not** call any production drag routine when computing
  the reference: the oracle re-implements `Cd(Re)` independently in
  `test_drag.f90::rhs_sn` and integrates with the self-contained RK4. This avoids
  the test passing for the wrong reason if both production and oracle share a bug.

## Driver

The driver `verif_driver` (the sole production-touching module) is shared with
the B/C families: it sets the IGLOO runtime flags, calls `setupRHS`/`packAuxVars`,
and drives the production `rhsStandard` through either the adaptive
`Run_ODESolver` or a fixed-step direct `SDIRK4`.

**Harness settings.**
1. Fixed-step SDIRK4 runs one step per call (`XEND=X+dt` caps H): a call that
   spans several steps grows the step and the band pin fails.
2. The order legs use the default uround and `WORK(4)=1e-13` (Newton ≪ truncation)
   ⇒ clean p≈4. With `WORK(1)=1.1e-19` (a poor FD increment) and a huge RTOL
   (a loose `FNEWT`), SDIRK4's numerical Jacobian and the loose Newton stop
   contaminate the order test (p=5.8/3.25).

**Body acceleration.** The driver's optional `accel(3)` turns production's
`bodyForce`/`bodyAccel` on (A4); the terminal velocity (A2) is gated end to end by
`standard/body-force`.

**Gas sampled from a cell (E6a, E6b).** The driver's optional `nodes(9,8)`/`verts(3,8)` run
production's trilinear sampler (`ord2 = .true.`) on one cell, its local coordinates kept from one
right-hand side to the next as in a run. The sampler stops its Newton on a residual relative to the
cell; with an absolute stop of 1e-5 m a warm start that close is taken without a step and the gas is
sampled where the parcel was: both legs then miss the closed form by 3·10³ to 5·10³ tolerances.

## Unit tables

- `test_drag_lit.f90` (ctest `test_drag_lit`, GREEN): DL1 Stokes Cd·Re=24 exact;
  DL2 Chang≡Clift-Gauvin identity (24·0.0175=0.42, 4.25e4=42500; forms differ
  only in toll placement, measured 2.7e-16); DL3 Schiller-Naumann≡Wen-Yu low
  branch (identical expression, machine-zero).
- `test_drag_lit.f90`, against the sources (closed forms typed in the test, 1e-14 relative; DL9–DL13 as their rows say):

  | id | law | source | points | measured | RED (one line of `Lib_Drag.f90`) |
  |---|---|---|---|---|---|
  | DL4 | Newton, C_D = 0.45 | `[Shim06]` eq. 13 | Re = 10³, 10⁴, 10⁵ | 0 | 0.44: 2.2e-2 |
  | DL5 | Schlichting, 24/Re (1 + 3Re/16) | `[Shim06]` eq. 14, `[SP8039]` Table I | Re = 0.1, 1, 4 | 0 | 3Re/18: 4.8e-2 |
  | DL6 | Carlson-Hoglund, eq. 19 with C_D0 = Wen-Yu (eq. 16); at Ma = 0 exactly Wen-Yu | `[Shim06]` eqs. 16, 19 | Re = 1, 10, 100, 1000 × Ma = 0.1, 0.5, 1, 2; Ma = 0 | 0, 0 | SP-8039's printed sign, +0.427/M^4.63: Inf |
  | DL7 | Morsi-Alexander, a1 + a2/Re + a3/Re², one Re per band | `[MA72]` appendix (printed p. 207), K1/Re + K2/Re² + K3 | Re = 0.05, 0.5, 5, 50, 500, 2000, 7500, 2×10⁴ | 1.3e-16 | band-4 a2 46.5 → 45.6: 1.2e-2 |
  | DL8 | Chang and Clift-Gauvin, eq. 18 | `[Shim06]` eq. 18 | Re = 1, 10, 100, 1000 | 2.1e-16 | Chang's 0.42 → 0.43: 1.4e-3 (DL2 1.9e-2) |
  | DL9 | Henderson, Ma ≥ 1.75: its continuum limit 0.9 + 0.34/M² (Re 10²⁴) and free-molecule limit, the bracket 2 + 2/S² + 1.058 √(T_p/T_g)/S − 1/S⁴ (Re 10⁻²⁰); 1e-9 | `[Hen76]` eq. (2) and its text | Ma = 1.75, 2, 3, 6, 10 × γ = 1.4, 1.2 × T_p/T_g = 0.5, 1, 3 | 8.9e-12, 4.3e-11 | −1/S⁴ outside the bracket (`[Shim06]` eq. 20): −21.52 % (Ma 1.75, γ 1.4), −29.29 % (γ 1.2); free molecule +8.86 % |
  | DL10 | Henderson, Ma ≥ 1.75; 1e-12 | `[Hen76]` eq. (2) | Ma = 1.75, 2, 2.5, 3, 4, 6, 10 × Ma/Re = 10⁻⁴ … 10² (7 decades) × γ × T_p/T_g as DL9: 294 | 3.7e-16 | as DL9: −27.08 % |
  | DL11 | Henderson's bridge, 1 < Ma < 1.75; 1e-12 | `[Hen76]` eqs. (1)–(3) | Ma = 1.1, 1.25, 1.5, 1.7 × Re = 10, 100, 10³, 10⁴ × γ × T_p/T_g: 96 | 2.1e-16 | as DL9: −25.26 % |
  | DL12 | Henderson, Ma ≤ 1 (a witness); 1e-12 | `[Hen76]` eq. (1) | Ma = 0.3, 0.8, 1 × Re = 1, 100, 10⁴ (γ 1.4, T_p/T_g 1) | 1.9e-16 | — |
  | DL13 | the supersonic form with −1/S⁴ outside the bracket misses every DL10 and DL11 point by at least 1e-9 | `[Shim06]` eq. 20 | DL10, DL11 | smallest miss 3.5e-5 | (holds on either code: it keeps DL10 and DL11 able to see the placement at every point) |

  The coded Morsi-Alexander fit jumps at its band edges (a property of the published fit, not gated): 8.3e-5
  (Re 0.1), 4.0e-4 (1), 5.3e-5 (10), 1.2e-4 (100), 4.0e-3 (1000), 5.6e-4 (5000), 2.3e-2 (10⁴), relative. The
  e2e cases `standard/drag-morsi` and `standard/drag-chang` hold the two laws along a slip relaxation.
- `test_drag_probes.f90` (ctest `test_drag_probes`, ordinary gate, a regression pin; a failing probe
  turns it red): XD1/XD2 Crowe/Hermsen Cd finite at Re=1e3,Ma=2 (an exp coded in the denominator gives
  Cd=3.2e20/3.6e20); XD3 Putnam 3.6% jump @Re=1000 (the published form's); XD4 Henderson continuity
  @Ma=1.75 (a blend-slope jump there: 0.97% rel at Re=100); XD5 Wen-Yu 1.9% jump @Re=1000 (minor,
  the published form's).

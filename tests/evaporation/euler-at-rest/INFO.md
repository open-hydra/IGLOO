# INFO — evaporation/euler-at-rest (the Eulerian field of a drop at rest, e2e)

## Reference
Closed forms, no external dataset. The d² law (Godsave 1953, Spalding 1953; `[God53]`, `[Spa53]` in
[../../REFERENCES.md](../../REFERENCES.md)) with the Stefan-blowing reduction of the heat (Miller, Harstad and Bellan
1998, eq. 17–19, `[MHB98]`): at zero Reynolds number the blowing factor f₂ = b/(eᵇ − 1), b = ln(1 + B_T), makes the
Nu = 2 heat equal the latent sink, so the drop keeps its temperature and d² falls linearly,
K = 8 k_g ln(1 + B_T)/(c_p,g ρ_p), t_life = d₀²/K, ∫m dt = (2/5) m₀ t_life. A drop without evaporation heats as
T = T_g − (T_g − T₀) e^(−t/τ_T), τ_T = ρ_p c_p d²/(12 k_g). Stokes drag: v = s (1 − t/t_life)^a, a = t_life/τ₀.

## What it pins
A segment deposits its count and its mass by residence time (`npdot Tstay`, `npdot ∫m dt`), whatever its path; its
momentum and energy are path means of the parcel's state. A segment whose path is below `toll` (10⁻²⁰ m) has no path to
weigh by: it deposits its mass times the weighted mean of its two end states, (w_s Z_s + w_e Z_e)/(w_s + w_e), w the
weight of the Euler moments (`src/lib/Lib_Integration.f90` `computeEulField`, `eulerEnd`), the end state before the
jumps applied at the segment's end (a phase change, a breakup event, a coupler's exchange), which the path moments never
see; a segment that holds no mass deposits no momentum or energy. A drop at rest in a gas at rest feels no drag and its
path is exactly zero.

## Legs (`check.py`, one run each; G1-o1 is the case's own run)
One database stream in `stuck-cell`'s box (the gas uniform at rest, 600 K) at (61.5925, 26.37, 36.37) mm, 0.137 of a
cell off the dual faces; `out-file = ALL`, `mollify = off`, Stokes drag and the Stokes heat law (Nu = 2).

| leg | drop | checks |
| :--- | :--- | :--- |
| G1-o1, G1-o2 | 80 µm at rest, 300 K, d² law with blowing; gas orders 1 and 2 | exit time at t_life; Σ n_p V = ṅ t_life; Σ ρ_p V = ṅ (2/5) m₀ t_life; T_p = T₀; u_p = 0 |
| C-1e-25 … C-1e-6 | the same drop at 1e-25, 0.95 s\*, 1.05 s\*, 1e-15, 1e-6 m/s (s\* the speed whose first segment's path is `toll`) | G1's count and mass on every leg; Σ T_p ρ_p V and Σ u_p ρ_p V against a quadrature of the drag law's speed, segment by segment (the path means where a segment has a path, the two-end means where it has none); the energy's step across `toll` = the first segment's path mean less its time mean |
| H1-o1, H1-o2 | 80 µm, no evaporation, heating at rest | Σ T_p ρ_p V against the two-end rule over the rows, and against ṁ ∫T dt within the trapezoid's error term |
| H2-o1, H2-o2 | 20 µm, d² law without blowing: heats while it evaporates, burns out inside its first segment | T_p = the mass-weighted two-end mean, the start temperature |
| N1 | 40 µm, model 6: nucleates at T-nuc = 0.8 T-melt inside its first segment and holds T-melt (h-fus 3·10⁷ J/kg: the plateau outlasts the run); T₀ = 2 T-melt − T-nuc | T_p = T-melt (the first segment's mean with its end before the jump); Σ T_p ρ_p V against ṁ ∫T dt within the trapezoid's error term, the end after the jump more than three such terms off |
| W8-o1, W8-o2, W8F | 20 µm, model 8: burns with its oxide carried (`burn-box-cap`'s material line and table) from T₀ = 600 K to burnout in one segment; W8F failed by `fail-after`, its segment reverted to the last accepted state | T_p = (m₀ T₀ + m_e T_e)/(m₀ + m_e), m_e the metal and its oxide at the end: the weight of model 8 is the drop's whole mass |

The weights of the other models: models 3 and 7 weigh by 1, the arm models 1 and 6 run (H1, N1); model 5 shares
model 2's arm (G1, C, H2). Model 4 weighs by m ṅ, but at rest its breakup rate is zero (`breakupOde` returns zero below
a slip of `toll`, `src/lib/Lib_Breakup.f90`): ṅ is constant over a segment and cancels in the mean, so no drop at rest
can tell m ṅ from m. The guard on a zero total weight only keeps the division defined: a segment holding mass whose two
ends both weigh zero is reached by no deck. Not gated here: the meridian frame of the end velocities on a wedge (at rest
they are zero). The end before a coupler's exchange and a segment that holds no mass are gated by
`coupling/exchange-nan-offer` (an offer whose velocity is not a number, through the exchange driver).

## Tolerances
Named in `check.py`: 10⁻¹² for the sums (5 to 11 deposits, 16 digits); 10⁻⁸ for the integration (the solver's 10⁻¹¹ per
step over at most 10³ steps), and for the speed legs' energy and momentum against the quadrature (RK4 and Simpson,
good to 10⁻¹¹; the drag's factor Re/(Re + 10⁻²⁰) is in it); the burnout bound (m_b/m₀)^(2/3) on the exit time;
10⁻⁹ K for the blowing balance; the trapezoid's Σ h³/12 max|T''| for H1, its t_n³/12 max|T''| on N1's first segment
plus (T-melt − T-nuc) times the crossing time's interpolation, Δt²/(8τ); 10⁻⁹ for N1's T_p = T-melt (rounding);
2·10⁻⁶ (T_e − T₀) + 2·10⁻⁶ K for W8's mean (the rows' E13.6 mass and 10⁻⁶ K temperature). The momentum of a segment with a path at a
speed below the step of SDIRK4's finite-difference Jacobian, √(1.1·10⁻¹⁶ · 10⁻⁵) = 3.3·10⁻¹¹ m/s (1.05 s\*,
1e-15 m/s), is held to its bound 0 < Σ u_p ρ_p V ≤ ṅ m₀ s t_exit only: that step, far above the speed, gives a wrong
Jacobian of the moment m v|v| (not of the path |v| nor of the energy m T|v|, linear in v), and the Newton iterate of a
moment far below the absolute tolerance stays inexact (8.2·10⁻² and 1.0·10⁻⁴ off the quadrature; with a step relative to
|v|, 9.2·10⁻¹⁰ and 1.7·10⁻⁹).

## RED
On a deposit that drops a segment below `toll`: the field is empty at both gas orders (Σ n_p V
= 0 against ṅ t_life = 1.2546·10⁴, no cell), the heating drop deposits nothing (Σ ρ_p V = 0 against ṁ t_exit =
2.2·10⁻⁵ kg), and at 1.05 s\* only the first segment is deposited (Σ n_p V 7.98·10⁻¹ short), and the nucleating
and the burning drops deposit nothing (Σ ρ_p V = 0); 51 FAIL lines. On a deposit that reads a segment's end after the jumps at it: N1's
T_p is 11.55 K off T-melt and its Σ T_p ρ_p V 2.877·10⁻⁴ off ṁ ∫T dt (bound 5.861·10⁻⁵); 2 FAIL lines.

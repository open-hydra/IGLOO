# A Shared Step

In a time-accurate run ([Time-accurate runs](../../../user/configure/numerics.md#time-accurate-runs)) a parcel does
not cross the domain in one integration: it advances with the gas, one step $\Delta t$ at a time, stage by stage with
the gas solver's Runge-Kutta rows. A parcel holds $N$ particles of mass $m$; with drag and heat only, its conserved
state is

$$
U = \left(x,\; P = M v,\; E = M\left(h(T) + \tfrac12 \lvert v\rvert^2\right)\right), \qquad M = N m,
$$

with $h$ on IGLOO's enthalpy datum. The velocity and the temperature follow from $U$; $N$ and $m$ do not change, and
the diameter does only with a density table, $d = (6m/(\pi\rho_p(T)))^{1/3}$. The energy is never rebuilt from the
temperature inside a step.

## The stages

For $p$ stages, with $U_0$ the state at the step's start,

$$
U_k = U_0 + c_k\left(U_{k-1} - U_0 + \Delta t\, R(U_{k-1})\right), \qquad c = (1),\ (1, \tfrac12),\ (1, \tfrac14, \tfrac23),
$$

the Shu-Osher forms of the one-, two- and three-stage strong-stability-preserving schemes, of order $p$ for a parcel
that stays in its cell under a smooth drag law. A step that crosses a face meets a jump of the gas (gas order 1) or a
kink (gas order 2, multilinear on dual cells): the order is then 1 at gas order 1 and at most 2 at gas order 2,
whatever $p$; a drag law with a kink or a jump in the Reynolds number (Wen-Yu, Putnam at $\mathrm{Re} = 1000$) lowers
it in the same way. The rates $R = (v,\; M a,\; M(\dot h + v\cdot a))$ come from the parcel's own right-hand side at
$U_{k-1}$, against the gas the coupler handed for stage $k$: $a$ the drag acceleration, $\dot h$ the heat rate per
unit mass (convection, and with an emissivity the grey-body exchange with the cell's gas temperature). On a linear system
$\dot U = -U/\tau$ one step multiplies $U$ by the Taylor polynomial of $e^{-z}$ of order $p$, $z = \Delta t/\tau$.

The gas receives minus the parcel's rates at the same stage, $-M a$ and $-M(\dot h + v\cdot a)$, deposited into the
cell (the dual cell at gas order 2, then the volume partition of [Deposits on the Gas Mesh](../fields/index.md)) that
holds the stage's input state, without mollification. Gas and parcels then conserve momentum and energy stage by
stage: the drag work is taken at the parcel velocity on both sides.

## The step bound

The step IGLOO offers bounds the fastest coupled rate of any cell. For the parcels $j$ of a cell, with drag time
$\tau_j$ and thermal time $\tau_{T,j}$ ($1/\tau_T = h_c/(m c_p)$, $h_c = \mathrm{Nu}\, k \pi d + 4\varepsilon\sigma\pi d^2
\max(T_g, T_p)^3$),

$$
\lambda = \max\left(\max_j \frac{1}{\tau_j} + \sum_j \frac{\varphi_j}{\tau_j},\;
\max_j \frac{1}{\tau_{T,j}} + \sum_j \frac{\varphi_{T,j}}{\tau_{T,j}}\right),
\qquad \varphi = \frac{M}{\rho_g V_c},\quad \varphi_T = \frac{M c_p}{\rho_g V_c c_{v,g}},
$$

and the offer is $\Delta t \le r_1/\lambda$ over the cells, $r_1 = \min\left(1, ((p+1)!\,\varepsilon)^{1/(p+1)}\right)$,
$\varepsilon$ the `step-tolerance`. The bound is one of accuracy: at $\varepsilon = 10^{-3}$, $\Delta t\,\lambda = r_1
= 0.045$, $0.18$, $0.39$ for $p = 1, 2, 3$, against the stability limits 2 (one and two stages) and 2.51 (three
stages) of the rows.

$\lambda$ is an estimate. It is exact for the parcels of one cell at gas order 1 under Stokes drag: it then bounds the
spectral radius of the cell's coupled slip system, and the leading error of the order-$p$ step on the fastest mode is
about $\varepsilon$. Three limits:

- At gas order 2 a deposit spreads over up to eight geometry cells, and the coupled system's spectral radius can
  exceed the rate of every cell: by up to a factor 1.31 in a one-dimensional search of heavy loadings, 1.18 in a
  two-dimensional one.
- Under a drag law other than Stokes, $1/\tau = F/(m\lvert w\rvert)$ is the secant rate of the force along the slip
  $w$; its slope is larger by $1 + d\ln(C_D\mathrm{Re})/d\ln\mathrm{Re}$, which is 1.3 to 1.65 for Schiller-Naumann
  ($\mathrm{Re}$ from 10 to 1000) and 2 in the Newton regime. The local error of a step at the offer is then a few
  $\varepsilon$ rather than $\varepsilon$.
- `step-tolerance` has no upper limit. At the default the energy row's kinetic-energy defect is below 1 % of the
  parcel's slip kinetic energy per step; at $r_1 = 1$ ($\varepsilon \ge 1/(p+1)!$) it is 100 %, 25 % and 19 % of it
  for $p = 1, 2, 3$.

In the offer a parcel without slip takes its drag rate at a Reynolds number of at least $10^{-6}$: the Stokes limit
for a law with $C_D \to 24/\mathrm{Re}$, an essentially zero rate for a Newton-regime law (constant $C_D$); under
Schiller-Naumann the floor changes the rate by about $10^{-5}$ of it.

## The end of a step

After the last stage each parcel's position $x^{n+1}$ is located from its step-start cell, as the steady path follows
a segment: across a connected face into the partner block, through a periodic face into the partner cell, out of the
domain through any other boundary (the parcel ends there with its exit record and frees its slot). At a symmetry
plane the parcel takes the mirror image of its end state, position and velocity, and keeps its time: $\lvert v\rvert$
and $h$ are unchanged, so $E$ is, while the normal momentum $2P_n$ goes to the plane. A stage input state that lies
outside the step-start cell is looked up the same way, walking from the step's start: the partner cell of a connected
or periodic face, the mirror image across a symmetry plane (the gas it sees is that image's, and the force it deposits
is mirrored), the boundary cell for any other face.

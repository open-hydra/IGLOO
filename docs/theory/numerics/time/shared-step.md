# A Shared Step

In a time-accurate run ([Time-accurate runs](../../../user/configure/numerics.md#time-accurate-runs)) a parcel does
not cross the domain in one integration: it advances with the gas, one step $\Delta t$ at a time, stage by stage with
the gas solver's Runge-Kutta rows. A parcel holds $N$ particles of mass $m$; with drag and heat only, its conserved
state is

$$
U = \left(x,\; P = M v,\; E = M\left(h(T) + \tfrac12 \lvert v\rvert^2\right)\right), \qquad M = N m,
$$

with $h$ on IGLOO's enthalpy datum. The velocity and the temperature follow from $U$ (the mass and the diameter do not
change); the energy is never rebuilt from the temperature inside a step.

## The stages

For $p$ stages, with $U_0$ the state at the step's start,

$$
U_k = U_0 + c_k\left(U_{k-1} - U_0 + \Delta t\, R(U_{k-1})\right), \qquad c = (1),\ (1, \tfrac12),\ (1, \tfrac14, \tfrac23),
$$

the Shu-Osher forms of the one-, two- and three-stage strong-stability-preserving schemes, of order $p$. The rates
$R = (v,\; M a,\; M(\dot h + v\cdot a))$ come from the parcel's own right-hand side at $U_{k-1}$, against the gas the
coupler handed for stage $k$: $a$ the drag acceleration, $\dot h$ the heat rate per unit mass. On a linear system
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
$\varepsilon$ the `step-tolerance`: the leading error of the order-$p$ step on the fastest mode is then about
$\varepsilon$. The bound is one of accuracy: at $\varepsilon = 10^{-3}$, $\Delta t\,\lambda = r_1 = 0.045$, $0.18$,
$0.39$ for $p = 1, 2, 3$, against the stability limits 2 (one and two stages) and 2.51 (three stages) of the rows.
$\lambda$ bounds the spectral radius of a cell's coupled slip system; at gas order 2 a deposit spreads over up to eight
geometry cells, so there the per-cell rate is an estimate. A parcel without slip takes its drag time at a Reynolds
number of at least $10^{-6}$ (the Stokes limit).

## The end of a step

After the last stage each parcel's position $x^{n+1}$ is located from its step-start cell, as the steady path follows
a segment: across a connected face into the partner block, through a periodic face into the partner cell, out of the
domain through any other boundary (the parcel ends there with its exit record and frees its slot). At a symmetry
plane the parcel takes the mirror image of its end state, position and velocity, and keeps its time: $\lvert v\rvert$
and $h$ are unchanged, so $E$ is, while the normal momentum $2P_n$ goes to the plane. A stage input state that lies
outside the step-start cell is looked up the same way, walking from the step's start: the partner cell of a connected
or periodic face, the mirror image across a symmetry plane (the gas it sees is that image's, and the force it deposits
is mirrored), the boundary cell for any other face.

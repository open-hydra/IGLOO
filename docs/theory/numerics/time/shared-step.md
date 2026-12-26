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
holds the stage's input state, without mollification. The state is looked up from the step-start cell through the
faces in order, into the partner block of one connected face: off a wedge, a state beyond a second connected face is
rated and deposited in the cell before the first, at its crossing; on an axisymmetric wedge, a state past a sector
plane is followed through up to four connections and periodic transports. Gas and parcels then conserve momentum and
energy stage by stage: the drag work is taken at the parcel velocity on both sides.

## The step bound

The step IGLOO offers bounds the fastest coupled rate of the parcels and the gas. A parcel $j$ has the drag rate $a_j$
and the thermal rate $a_{T,j} = h_c/(m c_p)$ ($h_c = \mathrm{Nu}\, k \pi d + 4\varepsilon\sigma\pi d^2 \max(T_g,
T_p)^3$), and loads the gas cells it deposits into: its cell at gas order 1; at gas order 2 the cells of its dual cell,
cell $c$ taking the share $D_{cj}$ of the deposit ([Deposits on the Gas Mesh](../fields/index.md)). Per cell

$$
\lambda_c = \max\left(F\Big(\max_{j \to c} a_j + \sum_j L_j D_{cj}\,\frac{M_j a_j}{\rho_c V_c}\Big),\;
\max_{j \to c} a_{T,j} + \sum_j L_j D_{cj}\,\frac{M_j c_{p,j}\, a_{T,j}}{\rho_c V_c\, c_{v,c}}\right),
$$

the maxima over the parcels that load $c$, and the offer is $\Delta t \le r_1/\max_c \lambda_c$,
$r_1 = \min\left(\bar r_p, ((p+1)!\,\varepsilon)^{1/(p+1)}\right)$, $\varepsilon$ the `step-tolerance`. The bound is
one of accuracy: at $\varepsilon = 10^{-3}$, $\Delta t\,\lambda = r_1 = 0.045$, $0.18$, $0.39$ for $p = 1, 2, 3$,
against the stability limits 2 (one and two stages) and 2.51 (three stages) of the rows. Between steps a parcel is
rated on the gas of its cell; an offer inside a step (after a stage) rates it at its stage state, on the gas of the
cell the next stage locates that state in, and the parcel loads that cell (at gas order 2 the dual cell the next
stage takes there).

- **A bound.** For the linear slip system of the parcels and the gas (and the heat one) $\lambda_c$ bounds the
  spectral radius. An eigenvalue $-\mu$ gives $u = K(\mu)\,u$ on the gas cells, $K_{cc'} = \sum_j D_{cj}\varphi_{cj}
  a_j W_{jc'}/(\mu - a_j)$, $\varphi_{cj} = M_j/(\rho_c V_c)$, $W_j$ the weights with which the parcel samples the gas;
  so some row has $\sum_j D_{cj}\varphi_{cj} a_j \lVert W_j\rVert_1/\lvert\mu - a_j\rvert \ge 1$, and
  $\lvert\mu\rvert \le \max_j a_j + \sum_j D_{cj}\varphi_{cj} a_j\lVert W_j\rVert_1$. Inside the domain, and across a
  conformal connection or a periodic face, $\lVert W_j\rVert_1 = 1$; beside any other face the gas fill takes the ghost
  nodes from the interior (the linear fill $2u_1 - u_2$, a wall's mirrored normal velocity, a symmetry plane's even fit)
  and the weights reach at most $\lVert W_j\rVert_1 = 2$ per such axis: $L_j = 2^k$ for $k$ axes whose face is not a
  connection with a partner cell, 1 elsewhere.
  A dual cell across a connection holds the sum of its members, each parcel's load with the factor of the member it
  lies in, as the deposit is summed. At gas order 1 ($D$ and $W$ the parcel's own cell) $\lambda_c$ is the bound of
  the cell's parcels.
- **Where it is proven.** The factor is 1 across every connection with a partner cell (101, 103, 201), whether or not
  the two faces match node for node; a chimera face (102) takes 2. The bound is proven where every ghost node is a
  node of the partner block: a conformal connection, a periodic face. Where the faces do not match node for node a
  ghost node can lie in the partner's boundary dual cell, and a ghost node that no block holds keeps the linear fill:
  there the weights can reach 2 per axis under the factor 1, and the bound is not proven.
- **The drag factor.** Under a law other than Stokes $a_j = F_j/(m\lvert w\rvert)$ is the secant rate of the force
  along the slip $w$; the slope is larger by $1 + d\ln(C_D\mathrm{Re})/d\ln\mathrm{Re}$ (1.29 for Schiller-Naumann at
  $\mathrm{Re} = 10$, 1.65 at 1000, 2 in the Newton regime). $F$ is its upper limit over the parcels: the largest
  value of $1 + d\ln(C_D\mathrm{Re})/d\ln\mathrm{Re}$ of the configured law up to the parcels' largest Reynolds
  number, tabulated once (200 points per decade from $10^{-6}$ to $10^8$); 1 under Stokes drag. Under the laws that
  depend on the Mach number (Carlson-Hoglund, Henderson, Crowe, Hermsen) $\mathrm{Re}$ and the slip Mach number grow
  together along the slip at a fixed gas state, and the slope is larger by $1 + d\ln(C_D\mathrm{Re})/d\ln w = 2 +
  \partial\ln C_D/\partial\ln\mathrm{Re} + \partial\ln C_D/\partial\ln\mathrm{Ma}$: up to 3.3 (Carlson-Hoglund near
  Mach 0.8), 4.65 (Henderson just below Mach 1), 2.4 and 2.5 (Crowe and Hermsen near Mach 3), up to 1.8 to 2.3 times
  its value at Mach 0. $F$ is read from a table in both numbers at the parcels' largest Reynolds and slip Mach
  numbers (50 points per decade, $\mathrm{Re}$ from $10^{-6}$ to $10^8$, $\mathrm{Ma}$ 0 and from $10^{-4}$ to 10): at
  each node the largest slope over the nodes at or below it in both numbers and over the gas and parcel states the
  law takes, the ratio of specific heats from 1 to 5/3 and $T_p/T_g$ from 0 to 20 (Crowe's and Hermsen's slope does
  not grow above 20: their one table serves any $T_p/T_g$), with the one-sided slopes at the laws' branch ends
  (Henderson's Mach 1 and 1.75, Wen-Yu's $\mathrm{Re} = 1000$) and 0.5 % over the sampled maximum. Henderson's slope
  grows with $T_p/T_g$ in its transonic bridge: its table comes in three tiers, $T_p/T_g$ up to 20, 100 and 1000
  (the second up to 1.4 times the first tier, the third up to 2.9 times the first tier), each built at the first
  offer that needs it, and every offer reads the tier of its own parcels' largest $T_p/T_g$; above 1000 the offer
  stops. At $\gamma$ 1.4 and $T_p/T_g$ 1 the table exceeds the exact running maximum of the slope by 0.5 % at the
  median, by at most 5 % (Carlson-Hoglund), 12 % (Crowe), 11 % (Hermsen) and 29 % (Henderson, just above Mach 1.75).
  Over a table built for a parcel's own $\gamma$ and $T_p/T_g$ alone, a tier of Henderson's is 0.04 % larger at the
  median node at most and, at the median node above Mach 0.3, up to 2.5 % (first tier), 7 % (second) and 52 % (third,
  a parcel between $T_p/T_g$ 100 and 1000). Above $\mathrm{Re} = 10^8$ the slope no longer grows with $\mathrm{Re}$. Above Mach 10,
  at the smallest Reynolds numbers, Henderson's, Crowe's and Hermsen's slope keeps growing towards 2 and passes the
  table's last column by up to 0.7 %, 1.0 % and 1.4 % (Carlson-Hoglund's stays under it): a slip Mach number above 10
  stops the run. The thermal rate is linear in the temperature and takes no factor.
- **The cap.** The energy row advances with the stage velocity: one step leaves the parcel enthalpy short by a
  fraction of the slip kinetic energy, $r_1^2$ for one stage and about $r_1^4/4$ for two and three. $\bar r_p = 0.1$,
  $0.447$, $0.463$ keep it within 1 %; at the default it is 0.20 %, 0.03 % and 0.53 %. A tolerance whose $r_1$ passes
  the cap takes the cap, with a notice.

In the offer a parcel without slip takes its drag rate at a Reynolds number of at least $10^{-6}$: the Stokes limit
for a law with $C_D \to 24/\mathrm{Re}$, an essentially zero rate for a Newton-regime law (constant $C_D$); under
Schiller-Naumann the floor changes the rate by about $10^{-5}$ of it.

## Injection { #injection }

An inlet site is one boundary face cell of an inlet for one group, with the $P$ points the steady pinning puts in it
($P \ge 1$), its pending mass $M_s$, the clock of its last release $t_s$ (the run's start at first) and its count of
releases $k_s$. Its mass flow is the steady rate of its points: $\dot m_s = k_\rho(\lvert\dot m_\mathrm{gas}\rvert + G A)$ on a
401 or 411 face, $g_p A$ on a 402, 403 or 413 face. At the step's start $t^n$, before the stages, the site releases
one parcel when

$$
M_s > 0, \qquad n_s \le N, \qquad v\cdot(-\hat n) > 0, \qquad t^n - t_s \ge \frac{\tau}{N+1}, \quad \tau =
\frac{\ell}{\lvert v\rvert},
$$

$n_s$ the parcels it released that are still in its injection cell, $N$ the key `parcels-per-cell`, $\hat n$ the
outward normal of the face, $v$ the release velocity and $\ell$ the chord of the injection cell ahead of the point
along $v$ (the cell's span when no face is met; on one cell layer the k-faces are not met: the in-plane part of $v$
meets a lateral face, and $\ell$ is the distance along $v$ to its plane). The parcel starts at point $1 + (k_s \bmod P)$ with mass $M = M_s$,
its ID $b + s + S k_s$ ($s$ the site's index among the group's $S$ sites, $b$ the group's
largest ID when its sites started), its diameter drawn from its own stream (seeded by its family and ID),
$N_p = M/m$; then $M_s = 0$, $t_s = t^n$,
$k_s \to k_s + 1$, and for every site $M_s \to M_s + \dot m_s \Delta t$. The release is known when the step is offered:
`next_step` rates the parcel as a live one in its cell, so its load is in the bound of the step that makes it. A
parcel's mass is the face's inflow since the previous release, and in a steady inflow a site holds $N$ to $N+1$
parcels in its cell, released every $\tau/(N+1)$ while the count allows: the train carries the face's mass flow
exactly, step by step ($\sum_s M_s + \sum M = \sum \dot m_s \Delta t$). A parcel that slows in its cell holds the next
release back by the count, so the gaps go uneven; $\tau$ is the estimate of the face state, not a measured residence.

## The end of a step

After the last stage each parcel's position $x^{n+1}$ is located from its step-start cell, as the steady path follows
a segment: past a face between two cells the step's chord goes on from its crossing, with the velocity and the time
interpolated there; across a connected face into the partner block, through a periodic face into the partner cell, out
of the domain through any other boundary (the parcel ends there with its exit record and frees its slot). At a
symmetry plane the parcel takes the mirror image of its end state, position and velocity, and keeps its time:
$\lvert v\rvert$ and $h$ are unchanged, so $E$ is, while the normal momentum $2P_n$ goes to the plane. The chord,
along which a later crossing is found and the velocity at it interpolated, then goes on from its crossing of the
plane, mirrored (on a cell with plane faces a chord that starts past the plane by no more than the larger of the
containment band in which the cell holds a point and the walk's 1e-12 m set-back, which at a corner of less than a
right angle leaves the restart inside one plane past the other, crosses it at its start): a wall met after one plane,
or after the two of a corner, in the same step takes the crossing of the trajectory folded by the planes, its
velocity interpolated as on a chord without a plane. The walk takes three planes at most (faces between two cells,
connections and periodic faces count as none): after the third the chord goes on once more, and what it meets there
is met as on any pass, an exit recorded at its crossing (a wall's impact booked), an end in a cell kept.
A chord that meets a fourth plane, or whose walk crosses more than $2(N_x+N_y+N_z)+8$ faces
(summed over the blocks; on a wedge the sector planes have their own bound,
[Axisymmetry](../../../user/boundaries/symmetry-walls.md#axisymmetry-200)) in one pass, ends the parcel with bc 0 in
the exit records (at a fourth plane, at the image that plane gives),
and the step prints ` [WARNING] step <n>: <k> parcel(s) whose end position no cell holds: ended, bc 0 in the exit
records`. A stage input state that lies outside the step-start cell is looked up by the same walk from the step's
start, going on past each face between two cells: the cell that holds it, the partner cell of a connected or periodic
face, the mirror image across a symmetry plane (the walk goes on from its crossing of the plane towards the image;
the gas it sees is that image's, and the force it deposits is mirrored), the crossing point in the boundary cell for
any other face. Its gas and its deposit are those of that cell (at gas order 2, of the dual cell around the state).

# Inlets

Particles enter the domain only through the inlet faces (codes 401–403, 411 and 413), unless `[IGLOO-BC]` gives their
positions ([Parcel Injection](../configure/injection.md)). A steady run that pins parcels at its faces (a material
line with groups, no `[IGLOO-BC]` positions) stops at set-up on a boundary file that holds a code without an inlet
payload, 404–410, 412, 414–420, 501 or 502 (the pinning would read columns those cells do not carry): `IGLOO: a
steady run injects through codes 401-403, 411 and 413 only: the bc file holds code <c> on block <b> face <f> (no
inlet payload)`; a time-accurate run refuses them when it injects
([Injection at the inlet faces](../configure/numerics.md#injection-at-the-inlet-faces)).

## The codes

The codes differ in how they give the mass flow and the speed:

| Code | Name | What it sets |
|---|---|---|
| `401` | Inlet (krho) | Injection boundary; mass loading `krho` ≥ 0 per family, the fraction of the flow of the mixture. ATLAS writes column 1 as $k_\rho/(1-k_{\rho,\mathrm{tot}})$ and column 10 as $G$, $k_{\rho,\mathrm{tot}}$ the sum of `krho` over every family of every dispersed phase of the cell and $G$ the sum of the mass fluxes `gp` of its 402/403 records (the gas not included): the particle mass flow is $\dot{m}_p = \frac{k_\rho}{1-k_{\rho,\mathrm{tot}}} (\dot{m}_\mathrm{gas} + G A_\mathrm{cell})$. A 401 line without column 10 (an ATLAS before this rule), or a column 1 or $G$ that is negative or not finite, stops the setup (see [Several families](../reference/boundary-conditions.md#several-families)); a family whose column 1 is 0 in a cell pins no parcel there. The parcels start at $k_V$ times the gas velocity of the face, $\mathbf{u}_\mathrm{face}$ (see [The gas velocity of the face](#the-gas-velocity-of-the-face)). |
| `402` | Inlet (mass flux) | Injection boundary; particle mass flow specified as a flux $g_p$ [kg/(s·m²)]: $\dot{m}_p = g_p \cdot A_\mathrm{cell}$. |
| `403` | Inlet (mass flux variant) | Same as 402, the speed a factor $k_V$ on the gas speed of the injection cell (column 2) and the temperature absolute (column 5). |
| `411` | Inlet (krho, injection length) | A 401 whose column 2 is the injection length $\delta$ [m] in place of $k_V$: the parcels start at the speed of [The injection length](#the-injection-length-delta); every other column, the mass flow and the checks as 401. |
| `413` | Inlet (mass flux, injection length) | A 403 whose column 2 is the injection length $\delta$ [m] in place of $k_V$; every other column and the mass flow as 403. |

The direction, the radius and the size distribution are read in the same way for every code
([Inlet columns](../reference/boundary-conditions.md#inlet-columns)).

## What each parcel takes from its cell

A parcel takes its loading, velocity and temperature columns from the cell it starts in: the injection cell that placed it whenever that cell's containment test holds its point, also on an edge two injection cells share, and otherwise the cell the search finds. A parcel whose injection point no cell holds is not integrated, and the run log counts such parcels once per sweep: `[WARNING] N parcel(s) whose injection point no cell holds: not integrated`.

For a burning material with an oxide fraction at injection (`carried-0`), the loading (column 1) and the size
columns (6–8) describe the whole particle, metal and oxide, its diameter the equal-volume sphere of both
([Carried material at injection](../../theory/physics/combustion/carried.md#carried-material-at-injection)).

## Sizes

An inlet gives one diameter, a size law (`Normal`, `LogNormal`, `RosinRammler`) or a table of radii and mass fractions
([Size-Distribution Files](../reference/size-distribution.md)). Each parcel draws its diameter; `seed` in
`[IGLOO-Parameters]` sets the draws.

## The gas velocity of the face { #the-gas-velocity-of-the-face }

A 401 or 411 inlet takes as its reference gas velocity, the one $k_V$ (401) or the speed ratio over $\delta$ (411)
multiplies, the gas velocity of the inlet **face**, $\mathbf{u}_\mathrm{face}$, not that of the injection cell: next
to a wall that blows the gas in (a burning grain) the cell's velocity is set by the flow along the wall, not by the
gas leaving the face. With the `normal` direction token the parcel starts along $\mathbf{u}_\mathrm{face}$,
$\mathbf{v}_p = k_V\,\mathbf{u}_\mathrm{face}$ (a face at rest, speed 0 or below $10^{-20}$ m/s, gives the
inward face normal at that speed); with explicit angles it starts along the angles at the speed $k_V\,|\mathbf{u}_\mathrm{face}|$.

A coupler sets $\mathbf{u}_\mathrm{face}$ at every sweep: hydra-MI2 hands IGLOO the velocity of the face state of
MOSE's inflow flux (the inlets 401–404 of the gas, a grain of mode 2 among them; 0 while MOSE holds the face closed),
next to the gas mass flow $\dot m_\mathrm{gas}$. Run alone, IGLOO takes the face value of the first-order
least-squares extrapolation of the gas velocity that also gives $\dot m_\mathrm{gas}$ at setup. The 402, 403 and 413
inlets keep the gas velocity of the injection cell; the particle mass flow of every inlet is unchanged. Verified by
the `inlet-face-velocity` case (see [Injection](../../vv/injection.md#inlet-lattices)).

## The injection length $\delta$ { #the-injection-length-delta }

A 411 (413) cell is a 401 (403) whose column 2 is a length $\delta > 0$ [m]: each parcel starts, in place of
$k_V$, at the speed ratio $K = v/U$ that a particle of its own (sampled) diameter, released at rest, reaches over the
distance $\delta$ in the gas of its injection cell under the drag law of `[IGLOO-Physics] drag`; $U$ is the speed of
the reference gas velocity, the one $k_V$ multiplies on a 401/403 (411: of the face, $|\mathbf{u}_\mathrm{face}|$;
413: of the injection cell), and the direction is the 401/403 one. The drag gives
$dv/dt = (U - v)/\tau(w)$, $\tau(w) = 4\rho_p d^2/(3 C_d \mathrm{Re}\, \mu_g)$ at the slip $w = U - v$, with
$\mathrm{Re} = \rho_g w d/\mu_g$, the slip Mach number $w/a_g$, the temperature ratio $T_p/T_g$ ($T_p$ the parcel's
injection temperature) and $\rho_p$ the density of its injection mass at $T_p$ (the material's table, or its mixture
with the carried material at injection or with a frozen fraction); with $C_d = 24/\mathrm{Re}$,
$\tau = \rho_p d^2/(18\mu_g)$ and $-\ln(1 - K) - K = \delta/(U\tau)$.

IGLOO integrates
$dx/dW = U (1 - e^{-W})\, \tau(U e^{-W})$ in $W = -\ln(1 - v/U)$ by composite Simpson on panels of 0.05, bisects
(60 steps) the panel where $x$ reaches $\delta$, and gives $K = 1 - e^{-W}$; $K = 1$ when $W$ reaches 40 first
(a 1 µm particle over a centimetre, for example).

The setup log counts the cells once:
`[IGLOO] injection length delta (codes 411/413) on N inlet cells: ...`. A parcel whose reference gas speed is 0
or not finite takes $K = 1$ without a march (the limit $U \to 0^+$, where the relaxation length $U\tau$ vanishes: the
parcel leaves at the gas speed, 0, or carries the non-finite gas state on as a 401 with $k_V = 1$ would); the run log
counts those parcels once per sweep: `[IGLOO] N parcel(s) of a 411/413 inlet given the speed ratio 1, no march over
delta: ...`.

A ratio that is not finite at a finite gas speed above 0 (no finite relaxation time: a zero gas
viscosity, a zero diameter, a non-finite gas density; also a negative march step, a drag law giving $C_d < 0$) is a defect, not a state to carry on: the run stops
(`IGLOO: the speed ratio over delta is not finite: inlet 411 of block b face f cell (m,n), family c, parcel diameter
d m, delta δ m, gas speed U m/s`, the gas density, viscosity, temperature, γ and the particle density printed first;
under MPI every rank is aborted after the parcel loop).

A column 2 that is not a finite number above 0 stops the
setup (`IGLOO: bc.txt 411/413 inlet: field 2 (delta) must be a finite number > 0`, the record, block, face, cell and
the field printed first), and so does a 411/413 cell under `drag = NoDrag`
(`IGLOO: bc.txt 411/413 inlet: the speed over delta needs a drag law (drag = NoDrag)`).

Verified by
`test_injection_ratio`, `test_bc_families` and the `inlet-delta`, `inlet-delta-u0`, `refuse-bc-delta-negative`,
`refuse-bc-delta-zero`, `refuse-bc-delta-nan`, `refuse-delta-nodrag` and `stop-delta-march-nonfinite` cases (see
[Injection](../../vv/injection.md#inlet-lattices)).

## Several families

Each material can have several populations, and each population its own inlet data: one copy of the boundary table per
family ([Several families](../reference/boundary-conditions.md#several-families)).

## Time-accurate runs

A time-accurate run injects through the same codes when `[IGLOO-BC] parcels-per-cell` is above 0: each boundary face
cell and family releases parcels in physical time at its pinned points, each one carrying the mass its face brought
in since the last ([Injection at the inlet faces](../configure/numerics.md#injection-at-the-inlet-faces)).

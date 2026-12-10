# Enthalpy and Size

A freezing drop's enthalpy includes the latent heat of fusion, and its volume depends on its frozen fraction. Both
are continuous across every change of phase.

## Enthalpy and the energy exchanged with the gas

The specific enthalpy includes the latent heat of fusion,

$$
h =
\begin{cases}
c_l\,T + h_\mathrm{off} & \text{liquid, undercooled} \\
c_l\,T_m + h_\mathrm{off} - f\,h_\mathrm{fus} & \text{plateau} \\
c_l\,T_m + h_\mathrm{off} - h_\mathrm{fus} - c_s\,(T_m - T) & \text{solid}
\end{cases}
$$

with $h_\mathrm{off}$ the datum of the material's enthalpy table (with a varying $c_l$, the table's own
$h_l(T)$ in place of $c_l\,T + h_\mathrm{off}$, see below).  It is continuous
across every event, so the recalescence and the start of melting exchange nothing
with the gas: the latent heat passes between droplet and gas only through the
plateau's $\dot Q$.  The source term values the stream at this enthalpy, so the
energy deposited in a plateau cell is the heat the droplet loses there,
$-\dot n_p\,\dot Q(T_m)\,\Delta t$ (negative while it melts), and the total deposited
by a droplet is $m\,[h(\text{entry}) - h(\text{exit})]$.

### A varying liquid heat capacity

With a varying liquid heat capacity the liquid's enthalpy is the table's $h_l(T)$, linear between the
integer nodes, and the state stays the temperature.  In the liquid phases

$$
m\,c_l(T)\,\frac{dT_p}{dt} = \dot Q, \qquad c_l(T) = h_l(i+1) - h_l(i),\quad i = \lfloor T \rfloor,
$$

the chord of the kelvin cell holding $T$ (the index clamped to the table's end segments): the exact
derivative of the interpolated $h_l$, so the energy the source term books closes to the integrator's
error.  The recalescence takes the table's enthalpy difference,

$$
f_0 = \frac{h_l(T_m) - h_l(T_n)}{h_\mathrm{fus}},
$$

and a droplet that freezes whole lands at $T = T_m - [h_l(T_m) - h_l(T_n) - h_\mathrm{fus}]/c_s$; a plateau that
melts to $f = 0$ continues as a liquid at the $T$ where $h_l(T) = h_l(T_m) - f\,h_\mathrm{fus}$.  The enthalpy is
$h_l(T)$, $h_l(T_m) - f\,h_\mathrm{fus}$ and $h_l(T_m) - h_\mathrm{fus} - c_s\,(T_m - T)$; the solid keeps its
constant $c_s$.  The chord changes at every integer kelvin, a step the integrator meets once per kelvin of cooling.

## Density and diameter

The droplet's mass changes only at a breakup event; its volume is that of its liquid part
at the liquid density $\rho_l$ plus that of its frozen fraction at the solid density
$\rho_s$,

$$
d = \left(\frac{6\,m}{\pi}\left[\frac{1 - f}{\rho_l(T_p)} + \frac{f}{\rho_s}\right]\right)^{1/3}.
$$

$\rho_l$ is the material's density, a constant or a table read at the droplet's temperature: under solidification
the table is the liquid's. $\rho_s$ is the solid's density; without it the frozen fraction takes $\rho_l$, so a constant density
keeps one diameter in every phase and a table gives the table's value at the droplet's
temperature in every phase.  With $\rho_s > \rho_l$ the recalescence shrinks the droplet in
one step (from $f = 0$ to $f_0$), the plateau shrinks it continuously, and the solid keeps
$d_s = (6m/(\pi\rho_s))^{1/3}$; a droplet injected solid has the injected diameter, its
mass $\rho_s\,\pi d^3/6$.  The diameter enters the convective and radiative heat and the
drag; the enthalpy is per unit mass and does not depend on it.  A TAB or ETAB droplet that
breaks up while liquid freezes with the mass of its last breakup.

When Hydra's Eulerian coupling asks IGLOO for a cell's drag and heat, the diameter is rebuilt from the particle and
number densities at the liquid density: the Eulerian state carries no frozen fraction, so with a solid density it sizes a frozen particle
$(\rho_s/\rho_l)^{1/3}$ too large.

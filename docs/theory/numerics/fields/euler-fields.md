# Euler Fields

Per family and cell, the Euler fields accumulate, over the residences, with $T_\mathrm{stay}$ the residence time,
$\delta L$ the arc length and $V$ the deposit cell's volume:

| Field | Numerator |
| :--- | :--- |
| density | $\sum \rho_p \cdot T_\mathrm{stay} / V$ |
| number density | $\sum \dot{n}_p \cdot T_\mathrm{stay} / V$ |
| velocity | $\sum \rho_p\,\mathbf{v}_p \cdot \delta L^{-1} \cdot T_\mathrm{stay} / V$ |
| temperature | $\sum \rho_p\,T_p \cdot \delta L^{-1} \cdot T_\mathrm{stay} / V$ |

The density row is the **constant-mass** form, with $\rho_p\,T_\mathrm{stay} = \dot m\,T_\mathrm{stay}$, $\dot m$ the stream
flow. For a material that loses mass the drop's mass is inside the integral, and the **number rate multiplies it**: the
parcel carries $\dot n_p$ drops per second, not one,

$$
\rho_p^{\,\mathrm{cell}} \;=\; \frac{1}{V}\sum_p \dot{n}_p \int_{\mathrm{cell}} m_p\,\mathrm{d}t .
$$

This matters beyond the density: the velocity and temperature are their numerators **divided by** the density, so a
density missing $\dot n_p$ would scale them by it too.

A segment with no path ($\delta L$ below $10^{-20}$ m: a parcel at rest) contributes by its residence time all the
same: its density and number density as above, and as velocity and temperature numerators its density times the mean
of its start and end states, each weighted by the parcel's weight in the moments (1, the drop's mass, or the stream's).
The end state is the one before the jumps applied at the segment's end (a phase change, a breakup event, a coupler's
exchange), as for the moments; a segment that holds no mass adds no numerator.

The integrals come from moments integrated with the parcel's state: the arc length, the velocity and temperature
along it, and the mass or number moment. At the second gas order $V$ is the dual cell's. On a wedge the momentum moment
is in the meridian frame, as for the source. A step that ends on a numerical failure is taken back to its last accepted
state and deposited up to it.

## From the numerators to the averages

After every parcel is integrated, the fields are reduced to the geometry cells (the node classes of an interface
joined first), mirrored into every block that covers a chimera overlap (preserving the amount), smoothed
([Mollification](mollification.md)), and the velocity and temperature numerators are divided by the density:

$$
\langle\mathbf{v}_p\rangle = \frac{\sum \rho_p\,\mathbf{v}_p\,\delta L^{-1}\,T_\mathrm{stay}/V}{\sum \rho_p\,T_\mathrm{stay}/V}.
$$

When the state is the enthalpy, the averaged enthalpy is turned back into a temperature through the material's table.
Summed over the geometry cells, $\rho_p V$ equals the injected mass flow times the residence time.

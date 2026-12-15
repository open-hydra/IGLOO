# Heat Transfer

The convective heat a particle receives is

$$
\dot{Q} = \mathrm{Nu}\,k_g\,\pi\,d\,(T_g - T_p)
$$

in watts, with $\mathrm{Nu}$ one of the six correlations below of the particle's Reynolds, Prandtl and Mach numbers,
or one of two constants: Stokes sets $\mathrm{Nu} = 2$ (conduction only), NoHeat $\mathrm{Nu} = 0$. The Prandtl
number comes from the local gas,
$\mathrm{Pr} = \mu_g\,\gamma\,R_g / ((\gamma - 1)\,k_g)$. The law is chosen once for every material
([Drag, Heat & Radiation](../../../user/configure/drag-heat.md)). A material with an emissivity adds the grey-body exchange of
[Radiation](radiation.md).

In the conduction limit, $\mathrm{Nu}=2$, a particle relaxes to the gas temperature in

$$
\tau_T = \frac{c_{p,p}\,\rho_p\,d^2}{6\,\mathrm{Nu}\,k_g}.
$$

How the heat enters each system's energy equation: [The Equations of Each System](../governing-equations/systems.md#energy-equation).

## Correlations

### JAXA1

$$
\mathrm{Nu} = 2.5\,\mathrm{Re}^{0.15} + 0.04\,\mathrm{Re}
$$

Ma-free empirical fit from the JAXA droplet-heat report series (Shimada 2006, eq. 45,
quoting NASA SP-8039 Table II).

!!! warning "No conduction floor"
    The published form has no constant $+2$ term: at $\mathrm{Re}\to 0$ it gives
    $\mathrm{Nu}\to 0$ instead of the stagnant-sphere limit $\mathrm{Nu}=2$, and — unlike
    JAXA4 and Kavanau–Drake, whose below-2 low-Re limit models rarefaction — carries no
    physical justification for it.  IGLOO uses the correlation as published.  Use
    JAXA2, JAXA3, or Ranz–Marshall if $\mathrm{Re}\ll 1$ accuracy matters.

---

### JAXA2

$$
\mathrm{Nu} = 2 + 0.37\,\mathrm{Re}^{0.6}\,\mathrm{Pr}^{1/3}
$$

Ranz-Marshall variant with a higher Re exponent.

---

### JAXA3

$$
\mathrm{Nu} = 2 + 0.459\,\mathrm{Re}^{0.55}\,\mathrm{Pr}^{1/3}
$$

---

### JAXA4

$$
\mathrm{Nu} = \left[\frac{1}{2 + 0.654\,\mathrm{Re}^{0.5}\,\mathrm{Pr}^{1/2}} + \frac{3.42\,\mathrm{Ma}}{\mathrm{Re}\,\mathrm{Pr} + \varepsilon}\right]^{-1}
$$

where $\varepsilon = 10^{-20}$; the base $0.654$ and the exponent follow NASA SP-8039 Table II's last
row; Shimada 2006 eq. 50 prints $\mathrm{Pr}^{1/3}$.  Compressibility-aware bridging form: the same
$1/\mathrm{Nu} = 1/\mathrm{Nu}_0 + 3.42\,\mathrm{Ma}/(\mathrm{Re}\,\mathrm{Pr})$ structure as
Kavanau–Drake, on a different incompressible base $\mathrm{Nu}_0$.

---

### Ranz-Marshall

$$
\mathrm{Nu} = 2 + 0.6\,\mathrm{Re}^{0.5}\,\mathrm{Pr}^{1/3}
$$

Standard incompressible correlation valid for $\mathrm{Re} < 2\times10^5$.

---

### Kavanau-Drake

Let $\mathrm{Nu}_0 = 2 + 0.459\,\mathrm{Re}^{0.55}\,\mathrm{Pr}^{0.33}$; then

$$
\mathrm{Nu} = \frac{\mathrm{Nu}_0}{1 + 3.42\,\dfrac{\mathrm{Ma}}{\mathrm{Re}\,\mathrm{Pr} + \varepsilon}\,\mathrm{Nu}_0}
$$

$\mathrm{Nu}_0$ enters the denominator as well: the correction is evaluated once, explicitly, not iterated.

## Conduction only

### Stokes

$$
\mathrm{Nu} = 2
$$

The conduction limit of a sphere in a gas at rest, taken at every Reynolds number: the thermal time
$\tau_T = \rho_p c_p d^2/(12\,k_g)$ does not depend on the slip. ICE names the same law `Stokes`.

## No convective heat exchange

### NoHeat

$$
\mathrm{Nu} = 0
$$

Not a correlation: the switch that removes the convective heat flux, $\dot{Q} = 0$, so a
parcel without other heat sources keeps its injection temperature.  It acts on this Nusselt
term only.  The latent sink of an evaporation model, the heat release of a combustion
model and the radiative exchange of [Radiation](radiation.md) still apply, and while an ASM or TC drop evaporates, the model's own gas-side heat replaces $\dot{Q}$ whatever the heat law.
The evaporation rate comes from the evaporation model's own transfer law, not from the heat law.

## Selection summary

| Law | Compressibility | Re range | Notes |
| :--- | :---: | :--- | :--- |
| JAXA1 | — | any | **no Nu = 2 floor** (see warning above) |
| JAXA2 | — | any | |
| JAXA3 | — | any | |
| JAXA4 | yes | any | Kavanau–Drake bridge on a $0.654\,\mathrm{Re}^{0.5}$ base |
| Ranz-Marshall | — | $\mathrm{Re}<2\times10^5$ | common default |
| Kavanau-Drake | yes | any | one-pass explicit |
| Stokes | — | $\mathrm{Re}\ll 1$ | $\mathrm{Nu} = 2$: conduction in a gas at rest, at any slip |
| NoHeat | — | any | $\mathrm{Nu} = 0$: no convective heat exchange |

## V&V

The correlations against the literature: [Nusselt laws](../../../vv/heat.md#nusselt-laws). End to end: the conduction
limit in [Temperature relaxation](../../../vv/heat.md#temp-relax) and the convective cases in
[Convective Nusselt](../../../vv/heat.md#conv-nu); NoHeat in [No exchange](../../../vv/drag.md#no-exchange). The radiative exchange
is checked term by term, in every system and against closed-form cooling histories, with a constant and a tabulated
emissivity ([Heat Transfer V&V](../../../vv/heat.md)).

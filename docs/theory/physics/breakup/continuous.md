# Continuous-Rate Models

These models add an equation for the number rate $\dot n_p$: the drops shrink and multiply at a constant stream
mass, towards a stable diameter $d_\mathrm{stable}$ over a breakup time $\tau$.

## Pilch-Erdman

Constants: $C_d$ and $B$.

Computes the dimensionless breakup time $T_{BT}$ from a five-branch $\mathrm{We}$–$\mathrm{Oh}$
map, then the stable diameter via

$$
V_{\Delta V} = \sqrt{\rho_g/\rho_p}\,(0.75\,C_d\,T_{BT} + 3\,B\,T_{BT}^2), \qquad
d_\mathrm{stable} = \frac{W_{e,c}\,\sigma}{\rho_g\,v_\mathrm{slip}^2\,(1 - V_{\Delta V})^2 + \varepsilon}
$$

The breakup-time scale $\tau = T_{BT}\,d / (v_\mathrm{slip}\,\sqrt{\rho_g/\rho_p})$, and the
parcel-number rate

$$
\dot{n}_p = -\frac{3\,n_p}{d}\,\frac{d_\mathrm{stable} - d}{\tau}
$$

Only fires when $\mathrm{We} > \mathrm{We}_c = 12(1 + 1.077\,\mathrm{Oh}^{1.6})$ and
$d > d_\mathrm{stable}$.

---

## Reitz–Diwakar

Constants: $\mathrm{We}_\mathrm{bag}$, $C_b$, $C_\mathrm{strip}$, $C_s$.

Distinguishes bag breakup ($\mathrm{We} > We_\mathrm{bag}$) from stripping breakup
($\mathrm{We} > C_\mathrm{strip}\sqrt{\mathrm{Re}}$):

| Regime | $\tau$ | $d_\mathrm{stable}$ |
| :--- | :--- | :--- |
| Stripping | $C_s\,d\,\sqrt{\rho_p/\rho_g}/(2 v)$ | $(2\,C_\mathrm{strip}\,\sigma)^2\,\mathrm{Re}/(\rho_g^2\,v^4\,d)$ |
| Bag | $C_b\,d\,\sqrt{\rho_p\,d/(16\sigma)}$ | $2\,\sigma\,\mathrm{We}_\mathrm{bag}/(\rho_g\,v^2)$ |

The parcel rate uses the same form as Pilch-Erdman:
$\dot{n}_p = -3n_p(d_\mathrm{stable} - d)/(d\,\tau)$.  The default constants are the
calibrated values of Reitz & Diwakar (1987): $C_s = 20$ (curve-fit) and $C_b = \pi$.

---

## Reitz KH-RT

Constants: $B_0$, $B_1$, $C_\tau$, $C_{RT}$, the shed limit and the Weber limit.

Kelvin-Helmholtz + Rayleigh-Taylor model.  With $r = d/2$, the gas Weber number
$\mathrm{We}_g$, $\mathrm{Oh} = \mu_p/\sqrt{\rho_p\,\sigma\,r}$ and
$\mathrm{Ta} = \mathrm{Oh}\sqrt{\mathrm{We}_g}$ (Reitz 1987, eqs. 4–5), the KH growth
rate, wavelength and timescale are

$$
\omega_\mathrm{KH} = \frac{0.34 + 0.38\,\mathrm{We}_g^{1.5}}{(1+\mathrm{Oh})(1+1.4\,\mathrm{Ta}^{0.6})} \sqrt{\frac{\sigma}{\rho_p\,r^3}}, \qquad
\lambda_\mathrm{KH} = 9.02\,r\,\frac{(1 + 0.45\sqrt{\mathrm{Oh}})(1 + 0.4\,\mathrm{Ta}^{0.7})}{(1 + 0.87\,\mathrm{We}_g^{1.67})^{0.6}}
$$

$$
\tau_\mathrm{KH} = \frac{3.726\,B_1\,r}{\lambda_\mathrm{KH}\,\omega_\mathrm{KH}}, \qquad
d_\mathrm{stable} = 2\,B_0\,\lambda_\mathrm{KH}
$$

RT growth rate, wavelength, and timescale:

$$
\omega_\mathrm{RT} = \sqrt{\frac{2\,|g_t(\rho_g - \rho_p)|^{3/2}}{3\sqrt{3\sigma}\,(\rho_p + \rho_g)}}, \qquad
\lambda_\mathrm{RT} = 2\pi\,C_{RT}\,\sqrt{\frac{3\sigma}{|g_t(\rho_g - \rho_p)|}}, \qquad
\tau_\mathrm{RT} = \frac{C_\tau}{\omega_\mathrm{RT}}
$$

where $g_t = (\mathbf{a}\cdot\mathbf{v}_p)/|\mathbf{v}_p|$ is the acceleration projected
along the particle velocity, and $\mathbf{a}$ is the drag acceleration.

The continuous ODE contribution is the KH stripping rate, active while no RT breakup is
pending, $d > d_\mathrm{stable}$ and $\mathrm{We}_g$ is above the Weber limit (6):

$$
\dot{n}_p = -\frac{3\,n_p}{d}\,\frac{d_\mathrm{stable} - d}{\tau_\mathrm{KH}}
$$

Two discrete events ride on top of it:

- **RT breakup** — once the RT clock exceeds $\tau_\mathrm{RT}$ with
  $\lambda_\mathrm{RT} < d$, the parent shatters into drops of diameter
  $\lambda_\mathrm{RT}$ (Beale & Reitz 1999, eq. 11): $n_p$ is multiplied by
  $(d/\lambda_\mathrm{RT})^3$ and $d$ reduced accordingly, conserving parcel mass.  No
  child parcel is created.
- **KH shed** — the mass stripped since the last event accumulates on the parent; once it
  exceeds the shed limit (3 % by default) of the per-drop mass and the product count would be at
  least the parent count (Reitz 1987 product-parcel rule), a child parcel of diameter
  $d_\mathrm{stable}$, with the parent's velocity, carries the stripped mass away, and the parent's count is
  restored.  Without evaporation the stream
  mass is constant and the stripped mass is the per-drop deficit since the last event.  With
  evaporation the drop mass $m$ also falls by evaporation, which never changes
  $\dot n$: with $n_0$ the number rate right after the last event, the stripped mass flow is
  $(\dot n - n_0)\,m$, the shed fires when it exceeds the shed limit times $n_0 m_0$ and
  $n_\mathrm{child} = (\dot n - n_0)(d/d_\mathrm{stable})^3 \ge n_0$, and the parent returns
  to $n_0$, so evaporated mass never enters a child.  The stripped mass leaves with the child and
  never enters the gas source: the parent's outgoing flux in the shed segment includes the
  child's birth flux, which the child deposits along its own path (see
  [What the Gas Receives](../coupling.md)).

The model is valid for $\mathrm{Oh} \le 1$ and $\rho_g/\rho_p \le 0.1$. IGLOO runs it outside that range too, and
the run log counts the evaluations that left it.

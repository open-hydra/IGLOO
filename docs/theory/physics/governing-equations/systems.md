# The Equations of Each System

Every system moves the parcel the same way ([Motion](index.md#motion)). The energy equation, and the equations of
the mass and the number rate, depend on the system ([the eight systems](../index.md#the-eight-systems)).

## Energy equation

With $c$ the heat capacity, the energy equation of each system is:

| System | Energy equation |
| :---: | :--- |
| 1, 3 | $m\,c\,\dot T_p = \dot Q_c + \dot Q_r$ |
| 2, 4 | $m\,c\,\dot T_p = f_2\,\dot Q_c + \dot Q_r + \dot m_\mathrm{evap}\,L_v$, $f_2$ the Stefan-blowing factor (1 unless blowing is on). Under ASM and TC the model's own heat replaces $f_2\,\dot Q_c$; with a temperature profile inside the drop the terms are taken at the surface temperature; see [The Drop's Energy](../evaporation/energy.md) |
| 5 | $m\,c\,\dot T_p = \dot Q_c + \dot Q_r + \beta_\mathrm{part}\,q_\mathrm{comb}\,\lvert\dot m\rvert$ ([Beckstead Law](../combustion/beckstead.md#heat-release)) |
| 8 | $(m_\mathrm{Al}\,c_\mathrm{Al} + m_\mathrm{ox}\,c_\mathrm{ox})\,\dot T_p = \dot Q_c + \dot Q_r + \beta_\mathrm{part}\,q_\mathrm{comb}\,\lvert\dot m_\mathrm{Al}\rvert$, on the sphere of metal and cap ([A drop that carries what it forms](../combustion/carried.md)) |
| 6, 7 | liquid $m\,c_l\,\dot T_p = \dot Q$, plateau $m\,h_\mathrm{fus}\,\dot f = -\dot Q$, solid $m\,c_s\,\dot T_p = \dot Q$, with $\dot Q = \dot Q_c + \dot Q_r$ ([Solidification](../solidification/index.md)) |

When the state is the enthalpy, $m\,\dot h_p$ replaces $m\,c\,\dot T_p$.

## Mass and number rate

| System | Equations |
| :---: | :--- |
| 1 | none: the parcel keeps its mass and its number rate |
| 2 | $\dot m = \dot m_\mathrm{evap}$, the evaporation model's rate ([Evaporation](../evaporation/index.md)) |
| 3 | $\mathrm d\dot n_p/\mathrm dt = (\mathrm d\dot n_p/\mathrm dt)_\mathrm{brk}$, the breakup model's rate ([Breakup](../breakup/index.md)); the diameter follows from the parcel's constant mass flow |
| 4 | the two together, below |
| 5 | $\dot m$ the burning law's ([Combustion](../combustion/index.md)) |
| 6 | none: the drop's mass is constant |
| 7 | the number rate as in system 3, while the drop is liquid; the drop's mass is the stream's mass flow over $\dot n_p$ |
| 8 | $\dot m_\mathrm{Al}$ the burning law's and $\dot m_\mathrm{ox} = -\xi\,\nu\,\dot m_\mathrm{Al}$ ([A drop that carries what it forms](../combustion/carried.md)) |

System 4 evaporates and breaks up at once:

$$
\frac{\mathrm{d}m}{\mathrm{d}t} = \dot{m}_\mathrm{evap}
  - \frac{m}{\dot{n}_p}\left(\frac{\mathrm{d}\dot{n}_p}{\mathrm{d}t}\right)_\mathrm{brk}, \qquad
\frac{\mathrm{d}\dot{n}_p}{\mathrm{d}t} = \left(\frac{\mathrm{d}\dot{n}_p}{\mathrm{d}t}\right)_\mathrm{brk},
$$

so that $\mathrm{d}(\dot{n}_p m)/\mathrm{d}t = \dot{n}_p\,\dot{m}_\mathrm{evap}$: breakup shrinks each drop and raises
$\dot n_p$ at a constant stream mass; evaporation shrinks each drop at a constant $\dot n_p$. In diameter,
$\mathrm{d}d/\mathrm{d}t = (d_\mathrm{stable} - d)/\tau + 2\dot{m}_\mathrm{evap}/(\rho_p \pi d^2)$.

Evaporation shrinks the drops of a parcel, never their number. A breakup event (TAB, ETAB, or the RT breakup of
KH-RT) sets a new diameter and scales the number rate so that the stream mass $\dot n_p\,m$ is kept.

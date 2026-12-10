# Event Location

A freezing drop changes phase at a threshold: nucleation, the end of the plateau, melting
([Solidification](../../physics/solidification/index.md#phases-and-events)). The change is found after every
accepted solver step.

The event function of the current phase ($T_p - T_n$ before nucleation, $1 - f$ or $f$ on the plateau, $T_m - T_p$
for the solid) is positive before its threshold. A step crosses the threshold when it ends strictly past it from a
start at or before it.

The step is then aborted and the state interpolated linearly to the crossing: the event function vanishes there, and
the interpolation error lies in the crossing time. The transition is applied to the state by absolute assignment, and
the trajectory resumes from the crossing.

A step that crosses a threshold and a cell face together is first refined toward the face. A threshold found strictly
passed at the start of a segment is applied there, from the current state, with the same enthalpy balance.

The transition lands inside the new phase: a plateau that freezes becomes a solid at no more than $T_m$, a solid that
melts a plateau at no more than $f = 1$. The interpolated crossing lands on its threshold up to rounding. The clamp
keeps a landing that rounding would put past the new phase's own threshold from being sent straight back, and moves
the enthalpy by at most $c_s$ or $h_\mathrm{fus}$ times that rounding.

Within a phase there is no clamp or penalty on $f$: the events own the crossings of 0 and 1.

# When a Parcel Ends

A parcel's integration ends when it leaves the domain, at the end time when one is set, or for one of these reasons:

| Reason | What happens |
| :--- | :--- |
| **burnout**: an evaporating or burning drop's mass reaches $m_b = \min(10^{-6} m_0, 10^{-20}\ \mathrm{kg})$ | the drop is consumed; what it carried into the cell goes to the gas (a step that ends below zero mass is set to zero). $m_0$ is the reference mass: at injection, a child's at its birth, a KH-RT drop's at its last RT breakup or KH shed |
| **the integrator fails**, or the state stops being finite | the parcel returns to its last accepted step and is deposited up to it; a consuming drop gives its remnant to the gas, or forms its residue ([The burnout residue](../../physics/combustion/residue.md)) |
| **too many integrator calls** on one segment | as a failure, with a warning |
| **stuck in a cell**: more than 10 segments in one cell without a crossing (reflections not counted) | dropped, with a message |
| **bouncing in place**: every 100 reflections, closer than 0.1 mm to the previous checkpoint | dropped, with a message |
| **too many reflections** (10 000 by default) | dropped, with a message |
| **too many segments**: 500 000 | dropped, its exit record written |

In the equations, a trial state of the implicit integrator may be unphysical (a negative mass or number rate). Any
right-hand side that is not finite is replaced by a huge value, so the integrator rejects the step instead of carrying
the error on. On a freezing drop there is no clamp on the frozen fraction: the events own its crossings of 0 and 1.

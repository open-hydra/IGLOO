# A Segment

A parcel's path is cut into segments, one per cell it crosses. Each segment runs these steps:

1. **Entry.** The parcel's state at the cell entry is recorded: it is what the deposit subtracts from.
2. **Time budget.** The time to cross the cell is estimated from the distance to its exit face along the velocity
   (on the gas dual cell at the second gas order); where it is not finite, a multiple of the Stokes time is used. The
   integration is allowed well past it: the integrator stops at the face.
3. **Integration.** After every accepted step IGLOO checks whether the parcel left its cell (or, at the second gas
   order, its gas dual cell, or the wedge sector), whether an event occurred, and whether the drop is consumed.
4. **Refinement onto the face.** A step that left the cell is taken back and retried with a shorter time, aimed at the
   face by the distance to it, until a step ends just past the face. The step is never shorter than the time to move
   a fraction of the containment tolerance, so the refinement cannot stall. A segment allows a bounded number of
   integrator calls (10 by default); a parcel that needs more ends at its last accepted step.
5. **Deposit.** The residence is deposited on the cell ([What the Gas Receives](../../physics/coupling.md)).
6. **Next cell.** The cell search finds the new cell ([Cell Tracking](../tracking/index.md)), or the boundary acts.
7. **Output.** Trajectory rows and scatter markers are written.

## What happens after each accepted step

- **Scatter cloud.** The parcel accumulates its number rate at entry times the step length, and writes a marker each
  time the sum crosses a multiple of the scatter quantum, at the fraction of the step where it does: the position on
  the cubic through the step's end positions and velocities, the other quantities linear. A step that is cut and
  integrated again counts once.
- **Burnout.** An evaporating or burning drop whose mass reaches the burnout mass $m_b$ is consumed
  ([When a Parcel Ends](end.md)).
- **Breakup events.** TAB, ETAB and KH-RT apply their events between steps; a KH-RT shed starts a new parcel. On a
  freezing material they act only on a liquid step.
- **Freezing events.** The step that ends strictly past the threshold of the current phase (the nucleation
  temperature, a frozen fraction of 0 or 1, the melting temperature) is cut: the state is interpolated linearly to the
  crossing and the phase change applied there, landing inside the new phase. A step that also crosses a face is
  refined first; a threshold passed at the start of a segment is applied there
  ([Event Location](events.md)).

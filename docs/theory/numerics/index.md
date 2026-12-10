# Numerics

Each parcel is integrated on its own, from its injection to its exit, by an adaptive ODE solver. Its path is cut
into segments, one per cell it crosses; what it carries in and out of each cell is deposited there.

| Topic | What it covers | Pages |
|---|---|---|
| The gas at a parcel | first- and second-order interpolation, the ghost ring | [Gas-State Interpolation](gas-interpolation.md) |
| Injection | placing parcels on the inlet faces or at given points, drawing their diameters | [Placing the Parcels](injection/index.md), [Diameter Sampling](injection/sampling.md) |
| Time integration | the integrators, a segment, events, the end of a parcel | [Time Integration](time/index.md), [A Segment](time/segment.md), [Event Location](time/events.md), [When a Parcel Ends](time/end.md) |
| Cell tracking | the containment test, the cell volumes, following a parcel from cell to cell | [Cell Tracking](tracking/index.md), [Following a Parcel](tracking/following.md) |
| Fields on the gas mesh | the deposits at the second gas order, block interfaces and chimera, the Euler fields, mollification | [Deposits on the Gas Mesh](fields/index.md), [Euler Fields](fields/euler-fields.md), [Mollification](fields/mollification.md) |

What the deposited fields hold is under [What the Gas Receives](../physics/coupling.md).

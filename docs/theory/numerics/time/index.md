# Time Integration

Each parcel is integrated on its own, from its injection to its exit, independently of every other parcel; the
parcels are shared among threads and processes. Its path is cut into **segments**, one per cell it crosses: the gas,
the deposits and the trajectory output all work cell by cell.

```mermaid
flowchart TD
    A["Enter a cell:<br/>record the entry state"] --> B["Integrate in time<br/>adaptive steps"]
    B --> C{"what ended<br/>the step?"}
    C -- "left the cell" --> D["Refine the step<br/>onto the face"]
    C -- "an event<br/>(breakup, freezing)" --> E["Apply the event"]
    E --> B
    D --> F["Deposit the residence<br/>on the cell"]
    F --> G{"next cell?"}
    G -- "inside the domain" --> A
    G -- "a boundary" --> H["Reflect, transport,<br/>or leave"]
    H --> A
```

## The integrator

Two adaptive integrators are available ([Integrator & Tolerances](../../../user/advanced/integrator.md)):

- **SDIRK4** (the default): an L-stable, stiffly accurate, fourth-order diagonally implicit Runge–Kutta method. Small
  drops make the equations stiff: the drag relaxation time $\tau_p = \rho_p d^2/(18\mu_g)$ can be far shorter than the
  time to cross a cell.
- **DOPRI5**: the explicit Dormand–Prince 5(4) method, faster where nothing is stiff (large, inert particles).

The tolerances apply to each state component. The mass of an evaporating or burning drop takes the tighter
$\min(\mathrm{atol}, 10^{-3} m_b)$ by default, $m_b$ the burnout mass: one absolute tolerance over states in kg, m, s and
K gives no control over the mass of a drop lighter than it, and in the last part of its life the solver's trial states
could reach a negative mass.

A segment, step by step: [A Segment](segment.md). How a change of phase is found within a step:
[Event Location](events.md). Why a parcel stops: [When a Parcel Ends](end.md).

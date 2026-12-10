# Breakup

Five breakup models are available, chosen per material ([Breakup](../../../user/configure/breakup.md)). They work in
two ways:

- **At a continuous rate**: Pilch–Erdman, Reitz–Diwakar and the KH stripping of Reitz KH-RT add an equation for the
  number rate $\dot n_p$: the parcel's drops shrink and multiply at a constant stream mass (systems 3, 4 and 7).
- **By events**: TAB, ETAB and the RT breakup and KH shedding of Reitz KH-RT change the parcel at a discrete instant,
  between two integration steps. TAB and ETAB add no equation, so their material stays in system 1, 2 or 6.

| Model | Continuous rate | Events | Creates new parcels |
| :--- | :---: | :---: | :---: |
| Pilch–Erdman | yes | no | no |
| Reitz–Diwakar | yes | no | no |
| Reitz KH-RT | yes | yes | yes |
| TAB | no | yes | no |
| ETAB | no | yes | no |

An event sets a new diameter and scales the number rate so that the stream mass is kept; on an evaporating drop it
also resets the drop's mass. On a solidifying material breakup acts on the liquid only, and stops at nucleation
([Breakup on the Liquid](../solidification/breakup.md)).

The models need the liquid's surface tension $\sigma$ and viscosity $\mu_p$, constants or tables in temperature read
at the drop's temperature ([Phase & Material Data](../../../user/phase.md#constants-and-tabulated-properties)). Each model's constants have published
defaults, which the input may change.

The models: [Continuous-Rate Models](continuous.md) (Pilch–Erdman, Reitz–Diwakar, Reitz KH-RT) and
[Event-Based Models](events.md) (TAB, ETAB).

## New parcels

Reitz KH-RT is the only model that creates parcels. A child starts where its parent shed it and is integrated after
the parents, in the same sweep, until no new child appears. Every parcel, parent or child, draws its random numbers
from its own stream, seeded from the run's seed, its family and its number, so the results do not depend on how the
parcels are shared among threads or processes.

## V&V

Every model against its source paper, the Weber sweeps end to end, the TAB and ETAB products beside Hsiang and
Faeth's correlations, and the KH-RT parent drop beside their core drop: [Breakup V&V](../../../vv/breakup.md).

# Run Control

IGLOO has no time loop and no restart. A run follows each parcel from its injection until it stops, and ends when every
parcel has stopped. The keys of this page are in `[IGLOO-Parameters]`, unless the table says otherwise.

## When a parcel stops

| It stops when | Set by |
|---|---|
| it leaves through a boundary face | [the boundary codes](../boundary-conditions.md#boundary-codes) |
| it has evaporated or burnt out | [Physical Models](models.md) |
| its time reaches `time-end` | `time-end` |
| it has reflected `max-reflections` times | `max-reflections`, in `[IGLOO-Numerics]` ([Grazing Reflections](../advanced/reflections.md)) |
| the integration cannot go on | [Integrator & Tolerances](../advanced/integrator.md) |

The exit record says where each parcel ended ([Exit locations](../reference/output-files.md#exit-locations)).

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `time-end` | off | every parcel still in the domain stops at this time [s], with a last trajectory row; its state goes to `snapshot-<mat>.dat` |
| `max-reflections` | `10000` | a parcel is dropped after this many reflections at boundary faces; below 1 keeps the value in force |

In a closed domain a parcel that neither evaporates nor burns may never stop. Set `time-end` there: without it, the
run stops once such a parcel has made more than 1 GiB of records in one file, and the message names the parcel. A
sweep that writes no file (hydra's `set_output`) counts the records it does not write and stops on the same parcel.

## Random draws

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `seed` | `42` | the seed of the random draws (injection diameters, TAB and ETAB breakup) |

## A few parcels only

`probe-ids` is a debugging aid: IGLOO integrates only the parcels it lists, by ID. Separate them with a space, and give
a range as `a-b` (`probe-ids = 1 2 6 496-497`). Absent or empty: all of them.

## The name of the phase

`phase` sets the prefix of the files: [Names of the files](../case-directory.md#names-of-the-files).

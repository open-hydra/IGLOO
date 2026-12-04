# Gas Field & Coupling

IGLOO moves the parcels through a gas that it does not change. The gas comes from a file, or from hydra in memory.

## Standalone or inside hydra

```mermaid
flowchart LR
    file["the gas file<br/>a frozen field"]
    hydra["hydra<br/>the field of its gas solver"]
    igloo(("IGLOO<br/>one sweep: every parcel,<br/>from its injection to its end"))
    out["OUTPUT/<br/>trajectories, sources,<br/>Eulerian fields"]
    file -- "standalone" --> igloo
    hydra -. "in memory, every sweep" .-> igloo
    igloo --> out
    igloo -. "mass, momentum and energy" .-> hydra
```

| | Standalone | Inside hydra |
|---|---|---|
| The gas | read once from `gas-file` | given in memory; `gas-file` is not read |
| Sweeps | one | as many as the coupled run asks for; each starts again from the injection |
| What the gas gets back | nothing: the sources are only written to `source.tec` | mass, momentum and energy |
| Output names | plain | from the second sweep on, they carry `-sweep<N>` (N = 1, 2, …) |

IGLOO has no time loop: a sweep follows each parcel from its injection until it
[stops](configure/run-control.md#when-a-parcel-stops). For the code of a coupled solver, see
[Coupling](../development/coupling.md).

## The gas file

`gas-file` in `[IGLOO-IO]` names it, and it is required for a standalone run. The mesh is read from it too.

The gas file is an ASCII Tecplot file of ordered zones, one per block, in BLOCK packing:

- a `VARIABLES` line, whose names may run on over the following lines up to the first `ZONE`;
- per block, a `ZONE` record with `I`, `J` and `K` (it may span several lines; the first line starting with a number
  starts the values);
- the node coordinates, then the variables, all at the nodes or all at the cell centres
  (`VARLOCATION=([...]=CELLCENTERED)`), the same in every zone.

Values may be separated by blanks, tabs, commas or line ends, and a line may be of any length.

A file with POINT packing, CR line ends, a value longer than 100 characters or a null value (`/`, `r*`) is read by
ORION's reader instead, which cuts every line at 1000 characters; the log then says
`[IGLOO] gas file read by ORION's reader:` and why. On a file whose lines are under 1000 characters the two
readers give the same field, bit for bit. Setting `IGLOO_TEC_FAST=0` in the environment sends every gas file to
ORION's reader.

## How the gas is sampled

`gas-order` in `[IGLOO-Numerics]` chooses between the value of the cell and a second-order reconstruction
([Numerics](configure/numerics.md#the-gas-at-a-parcel)).

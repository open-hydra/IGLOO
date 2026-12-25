# INFO — infrastructure/db-code-404 (assigned positions on a boundary file with a code without an inlet payload; e2e)

## What it verifies
A steady run with assigned positions (`[IGLOO-BC]` `x`, `y`, `z`) does not pin parcels at its faces, so it reads no
inlet payload and runs on a boundary file that holds a code without one: its own `INPUT/bc.txt`
(`refusals/make_bc_refusals.py`: `two-fam-bc-2blk`'s two blocks, one family, block 2's face 2 at x = 0.15 coded
404), its gas file `two-fam-bc-2blk`'s and `common/`'s phase file and properties, symlinked. Three parcels start at
x = 0.01 m, y = 0.015, 0.025, 0.035 m, z = 0.025 m with u = 1 m/s; the gas moves along x alone, so each keeps its y
and z and leaves through x = 0.15, where 404 acts as an outflow.

| id | gate | tolerance |
|---|---|---|
| D1 | the run reaches its stop condition, all parcels out of the domain | exact |
| D2 | one exit record per parcel, at x = 0.15 with its assigned y and z, code 404 | 1e-6 m (the F12.6 print) |

## RED
| solver | what fails |
|---|---|
| the steady refusal applied to assigned positions too | the run stops at set-up (exit 128): the exit gate, D1, D2 |

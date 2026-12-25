# INFO — infrastructure/zero-group-code-404 (only 0-group lines, a code without an inlet payload; e2e)

## What it verifies
A steady run whose every material line has 0 groups pins no parcel at its faces, so it reads no inlet payload and runs
on a boundary file that holds a code without one: the boundary file of `refusals/bc-code-404` (`two-fam-bc-2blk`'s
two blocks, one family, block 2's face 3 coded 404), its gas file `two-fam-bc-2blk`'s and `common/`'s properties,
symlinked, its own `INPUT/phase.txt` (`A 0`) and the refusal fixture's face-injection keys.

| id | gate | tolerance |
|---|---|---|
| G1 | the setup log names material 1, A, once as a 0-group line whose parcels are born only | exact |
| G2 | the run reaches its stop condition | exact |
| G3 | `injection-A.dat`, `outloc-A.dat`, `scatter-A.dat`, `trajectories-A.dat` hold no data row | exact |

## RED
| solver | what fails |
|---|---|
| the steady refusal without its 0-group clause | the run stops at set-up (exit 128): the e2e command's exit gate, G2, G3 |

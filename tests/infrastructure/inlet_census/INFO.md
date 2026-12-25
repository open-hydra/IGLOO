# INFO — infrastructure/inlet_census (inletCensus: the boundary codes an inlet census counts and refuses; unit)

## What it verifies
`inletCensus` (`src/lib/IGLOO_Mod_Inject.f90`) on two blocks whose six faces hold one cell each, built in the test
(`obj_block` faces with `Nm = Nn = 1`), every face coded 400 but the one the check sets.

| id | gate | tolerance |
|---|---|---|
| N1 | every code 400-421 and 500-503 on block 1 face 1: 401-403, 411 and 413 counted as inlet cells; 404-410, 412, 414-420, 501 and 502 returned as the bad code, on block 1 face 1; every other code neither | exact |
| N2 | 405 on block 2 face 4 and 406 on block 2 face 5: the bad code is the first met, 405, on block 2 face 4 | exact |

## RED
| census | what fails |
|---|---|
| a refused code dropped from the list (418) | N1 for that code |

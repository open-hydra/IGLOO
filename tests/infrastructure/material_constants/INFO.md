# INFO — material_constants (the constants of the materials and their models, unit)

`test_material_constants` (ctest `test_material_constants`, labels `unit;infrastructure;ini`).

## What it pins
A constant of a material comes from `input.ini` or from the material's line of the phase file, and a material takes
only the constants of the models it runs. The test drives the production routines on texts and on an `obj_material` it
builds, with no input file:

- `resolve_constants` (`IGLOO_Material_Constants`): every constant of every material, and where it comes from;
- `apply_constants`: those of the material's models, into the material;
- `select_material_models`, `read_breakup_constants` and `finalize_material_models` (`IGLOO_IO_INI`): the words of
  `[IGLOO-Physics]`, the published defaults of the breakup models, T-nuc and TAB's product-size scale.

The keys, their sections, the values and the slots of the breakup models are the test's own tables. What stops the run
is gated end to end by the [refusal cases](../refusals/INFO.md), and a full line of ATLAS by
[`atlas-line`](../../evaporation/atlas-line/INFO.md).

## Tests
Every comparison is exact: the reader's list-directed read and the compiler's literal round the same decimal string
correctly. TAB's scale is held to 1e-15, as a Γ folded at compile time may differ in the last bit.

| id | checks |
|---|---|
| MC1 | each of the 51 real constants alone, on the line and in its section: its source and its value, and no other constant given |
| MC2 | two materials: `input.ini` wins over the line; `-` leaves the material to its line; 0 is a value in `input.ini` and "not given" on the line; `Tboil`; another solver's sections are not read |
| MC3 | `carried` and `residue`: `none` and `off` are "not given" on the line and values in `input.ini` |
| MC4 | a line with every constant, every model off: every field of the material keeps its default (a `share` would turn the carrying model on) |
| MC5 | the same line with evaporation, burning, carrying or solidification alone on: its fields take their values and no others do; `Gallier21` takes no `share` |
| MC6 | each of the 23 breakup constants on a material of its model: its slot alone moves (`WeCrit` doubled, `method` sets `bpMethod`); a constant its model does not read moves nothing |
| MC7 | the five models without constants: the published defaults; TAB's scale with `n=4`, under `method` 2 and 1 |
| MC8 | the words of `[IGLOO-Physics]`: none, one for all the materials, one each, more than the materials; a material with 0 groups; burning over evaporation |
| MC9 | T-nuc: 0.8 T-melt when it is not given or 0, else its value |

## RED

| mutation | what fails |
|---|---|
| `apply_constants` takes `share` whatever the model | MC4 and MC5 |
| 0 on the line taken as a value | MC2 |
| the line wins over `input.ini` | MC2 and MC3 |
| a breakup constant looked up whatever the model | MC6, `Comega`, `Cmu` and `WeCrit` of ETAB |

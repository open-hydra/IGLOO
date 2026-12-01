# Boundary Conditions

IGLOO reads its boundary conditions from `INPUT/bc.txt`, a table written by
[ATLAS BCB](https://open-hydra.github.io/ATLAS/user-guide/bcb/). You choose the type of each face in ATLAS's sections
of `input.ini`; IGLOO applies the table and never reads those sections.

```mermaid
flowchart LR
    ini["input.ini<br/>[BCB-Block*] and the patches"]
    atlas["ATLAS BCB"]
    bc["INPUT/bc.txt<br/>one record per boundary face cell"]
    igloo(("IGLOO"))
    ini --> atlas --> bc --> igloo
```

## Boundary codes

Each record carries a code, which says what happens to a particle that reaches the face:

| Code | Type | What happens to the particle |
|---|---|---|
| `101` | Connection | it continues in the neighbouring block ([Connections & Chimera](boundaries/connections.md)) |
| `201` | Periodic | it re-enters through the partner face with the same velocity ([Periodic faces](boundaries/connections.md#periodic-faces-201)) |
| `102` | Chimera | it continues in the block that overlaps ([Chimera](boundaries/connections.md#chimera-faces-102)) |
| `105`, `106` | Cut-overlap | read and checked, then the setup stops: no parcel is tracked on such a mesh yet ([Cut-overlap faces](reference/connected-faces.md#cut-overlap-faces-105-106)) |
| `100` | Unresolved connection | it leaves: ATLAS found no partner or donor |
| `200` | Axisymmetry | it is rotated back into the wedge ([Axisymmetry](boundaries/symmetry-walls.md#axisymmetry-200)) |
| `300` | Symmetry | it is reflected ([Symmetry](boundaries/symmetry-walls.md#symmetry-300)) |
| `401`–`403`, `411`, `413` | Inlet | particles enter here ([Inlets](boundaries/inlets.md)) |
| `301` and all others | Wall or outflow | it leaves, and its exit is recorded ([Walls and outflows](boundaries/symmetry-walls.md#walls-and-outflows)) |

With `gas-order = 2` the code also sets the gas just outside the face
([The gas ghost ring](reference/connected-faces.md#the-gas-ghost-ring)).

## Choose the types in ATLAS

### `[BCB-Block*]` sections

Each mesh block has one `[BCB-Block<n>]` section that maps the six structured-grid faces to named patches:

```ini
[BCB-Block1]
face1 = in      ; -i face (low-i boundary)
face2 = out     ; +i face
face3 = wall    ; -j face
face4 = wall    ; +j face
face5 = wall    ; -k face
face6 = wall    ; +k face
```

Face numbering follows the structured-grid convention: faces 1/2 are the -i/+i boundaries, 3/4 the -j/+j, 5/6 the -k/+k.

### Patch sections

Each name appearing in `[BCB-Block*]` gets its own section defining the BC type and per-patch properties:

```ini
[in]
type = inlet
krho = 0.34       ; mass loading (≥ 0, a fraction of the mixture flow; ATLAS stops on a cell whose phases sum to 1)
dp   = 11.89e-6   ; Dirac particle diameter [m]

[out]
type = outlet

[wall]
type = wall
q    = 0.0        ; wall heat flux [W/m²]

[sym]
type = symmetry
```

ATLAS translates these to numeric `bcdef` codes in `bc.txt`. IGLOO does not parse the `[BCB-Block*]` or patch sections at run time.

## Guides and formats

| Codes | Page |
|---|---|
| `101`, `201`, `102`, `105`, `106`, `100` | [Connections & Chimera](boundaries/connections.md) |
| `300`, `200`, `301` and the others | [Symmetry, Walls & Axisymmetry](boundaries/symmetry-walls.md) |
| `401`–`403`, `411`, `413` | [Inlets](boundaries/inlets.md) |
| The records, and the copies of several families | [Boundary-Condition Records](reference/boundary-conditions.md) |
| The checks and the details at connected faces | [Connected Faces & Ghost Nodes](reference/connected-faces.md) |

Where the parcels start on an inlet is set in `input.ini`: [Parcel Injection](configure/injection.md).

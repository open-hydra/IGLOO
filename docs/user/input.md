# Input File Basics

IGLOO reads its settings from `input.ini`, in the case directory.

## Rules of the file

An INI file: sections in square brackets, with `key = value` lines inside them, and `;` starting a comment.

```ini
[SECTION-NAME]
key = value   ; comment
```

- A key you leave out takes its default, if it has one.
- The names are those of ICE and MOSE where the codes share a section.
- Separate the values of a list with **one** space: in `[IGLOO-BC]`, two or more are counted as extra values.

!!! warning "A key out of place stops the run"
    Keys are case-sensitive. A key that its section does not hold stops the run, and the log names the section it
    goes to. So does an `[IGLOO-*]` section that IGLOO does not read, or one given twice. Only `[IGLOO-BC]` and
    `[IGLOO-Erosion]` ignore a key they do not know: check its spelling in the [Parameter Registry](reference/registry.md).

!!! warning "Switches take words"
    The on/off keys (`out-traj`, `out-scatter`, `out-injection`, `out-time`, `timers`, `mollify`) read `off`, `false`, `no`, `0`
    or `F` (any case) as off, anything else as on. `corner-clear` takes exactly `on` or `off`. Write `on`/`off`,
    not `.true.`.

## Sections of other tools

IGLOO reads only its own sections. The same file usually holds ATLAS's too. What IGLOO needs from them reaches it
through the files ATLAS writes:

| Section | What ATLAS makes of it |
| :--- | :--- |
| `[GPB-Phase*]` | the materials with their constants, and their property tables: `phase.txt`, `properties.dat` |
| `[BCB-Block*]` | which patch each block face carries |
| `[<patch-name>]` | each patch's type and inlet data: `bc.txt` |

Mesh-generation sections are not needed: IGLOO takes its mesh from the gas file.

## A complete example

The `drag-stokes` test case: one material relaxing to a uniform gas under Stokes drag.

```ini
[IGLOO-IO]
gas-file    = INPUT/solfile.tec
print-dcell = 1          ; a trajectory row at every cell crossing
out-file    = S          ; source fields only

[IGLOO-Numerics]
gas-order    = 1         ; the cell-centre gas values
ode-solver   = H-sdirk4
relative-tol = 1e-11
absolute-tol = 1e-11

[IGLOO-Physics]
drag          = Stokes
heat-transfer = Ranz-Marshall

[IGLOO-BC]
ds = 10.0                ; parcel spacing on the inlet [cm]

; --- ATLAS's sections: IGLOO does not read them ---
[GPB-Phase1]
type = condensed-dispersed
rho  = 2950
cp   = 1250

[BCB-Block1]
face1 = in
face2 = out
face3 = wall
face4 = wall
face5 = wall
face6 = wall

[in]
type = inlet
krho = 0.34              ; mass loading
dp   = 11.89e-6          ; particle diameter [m]

[out]
type = outlet

[wall]
type = wall
q    = 0.0
```

Three keys are required to run IGLOO alone: `gas-file`, `drag` and `heat-transfer`. The constants that a model needs
must be given too ([Material Constants](configure/constants.md)).

## Where to look next

- [Configure](configure/index.md): how to switch each model and option on, and what each section holds.
- [Parameter Registry](reference/registry.md): every key, its default and its allowed values.
- [Case Directory](case-directory.md): the other files of a case.
- [Runtime Changes](configure/runtime-changes.md): settings read again at every sweep.

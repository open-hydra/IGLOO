# Case Directory

An IGLOO case is one directory: a settings file, `input.ini`, and a few data files in `INPUT/`. This page says what each
file holds and how the files are named.

```mermaid
flowchart LR
    ini["input.ini<br/>the settings of the run"]
    phase["INPUT/phase.txt<br/>one line per material:<br/>name, groups, constants"]
    props["INPUT/properties.dat<br/>properties against temperature"]
    bc["INPUT/bc.txt<br/>boundary conditions"]
    gas["the gas file<br/>mesh and gas field"]
    igloo(("IGLOO"))
    ini --> igloo
    phase --> igloo
    props --> igloo
    bc --> igloo
    gas --> igloo
```

ATLAS writes `phase.txt`, `properties.dat` and `bc.txt`; the gas solver writes the gas file. `input.ini` is written by
hand (or by ATLAS's GUI).

## Layout

IGLOO runs in the case directory and reads every path relative to it.

```text
my_case/
├── input.ini             ← solver configuration (IGLOO sections + ATLAS BC/material sections)
├── INPUT/
│   ├── solfile.tec       ← frozen gas field (Tecplot ASCII; name set by gas-file in input.ini)
│   ├── bc.txt            ← boundary condition table (numeric codes, ATLAS-generated)
│   ├── phase.txt         ← one line per material: name, groups, constants
│   └── properties.dat    ← thermodynamic property tables (Tecplot format: cp, rho, h vs T)
└── OUTPUT/               ← create it before the run
    ├── trajectories-<mat>.dat   ← one zone per parcel trajectory (X Y Z U V W T d_p m_p ID)
    ├── outloc-<mat>.dat         ← exit or stop location, speed, angle, area, boundary code, diameter per particle
    ├── injection-<mat>.dat      ← each injected parcel's state at injection
    ├── scatter-<mat>.dat        ← number-density scatter cloud
    ├── snapshot-<mat>.dat       ← each particle's state at time-end (only when time-end is set)
    ├── planes-<mat>.dat         ← one record per crossing of a plane normal to x (only when plane-x is set)
    ├── source.tec               ← gas-coupling source terms on the mesh
    ├── wall.tec                 ← what hits each wall face cell (only with wall-variables or [IGLOO-Erosion])
    └── euler<fam>.tec           ← equivalent Eulerian fields on the mesh, one per particle family
```

## Three things to know

- **The mesh is inside the gas file.** There is no separate mesh file, and IGLOO does not use a `MESH/` directory.
- **The density comes from `properties.dat`.** IGLOO never reads `[GPB-Phase*] rho` or `cp`: it reads the tables ATLAS
  made of them. Change the case file, then run ATLAS again.
- **`OUTPUT/` must exist** before the run.

## The files a case needs

| File | Holds | Written by | Page |
|---|---|---|---|
| `input.ini` | the settings, in the `[IGLOO-*]` sections | you | [Configure](configure/index.md) |
| `INPUT/phase.txt` | one line per material: its name, its injection groups and its constants | ATLAS | [Phase & Material Data](phase.md#the-phase-file) |
| `INPUT/properties.dat` | the property tables of every material, in temperature | ATLAS | [Phase & Property Files](reference/phase-format.md#the-property-table) |
| `INPUT/bc.txt` | the boundary code of every boundary face cell, and the inlet data | ATLAS | [Boundary Conditions](boundary-conditions.md) |
| the gas file (`gas-file`) | the gas field on the mesh | the gas solver | [Gas Field & Coupling](gas-field.md#the-gas-file) |
| a size-distribution file | the sizes of an inlet, when it uses a table | you | [Size-Distribution Files](reference/size-distribution.md) |

What each file of `OUTPUT/` holds is in [Output Files](reference/output-files.md).

## Names of the files

| Key | Default | Effect |
|---|---|---|
| `phase` in `[IGLOO-Parameters]` | absent: no prefix | the files take the prefix `<phase>-` |

It is the ATLAS name of the condensed phase (`[GPB-Phase*] name`), and must not contain `-`. For example:

| | `phase` absent | `phase = drop` |
|---|---|---|
| Read from `INPUT/` | `phase.txt`, `properties.dat`, `bc.txt` | `drop-phase.txt`, `drop-properties.dat`, `drop-bc.txt` |
| Written to `OUTPUT/` | `trajectories-A.dat`, `source.tec`, ... | `drop-trajectories-A.dat`, `drop-source.tec`, ... |

`gas-file` keeps the name you give. Inside hydra, an absent `phase` takes the name hydra assigns.

In the output names:

- `<mat>` is the name of a material, the first word of its line in the phase file. Each material has its own particle
  files.
- `<fam>` is the number of a family. The families (one per material and injection group) are numbered in the order of
  the phase file, so a single material with one group writes `euler1.tec`.
- A **carried material** (the 0-group line a burning material names with `carried`) has its own particle files, for
  its burnout residues, and one family after the injected ones
  ([The burnout residue](../theory/combustion.md#the-burnout-residue)).

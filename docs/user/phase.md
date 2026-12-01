# Phase & Material Data

The drops are made of one or more **materials**. The phase file names them, and the property table gives their
properties against temperature. The exact layouts are in [Phase & Property Files](reference/phase-format.md).

## The phase file

`INPUT/phase.txt`, written by ATLAS:

```text
condensed-dispersed
A   1 q-comb=1000000 K-burn=2.0e-6 n-burn=1.8 X-eff=0.5 beta-part=0.3 T-ign=550 share=0.2 yield=1.889441 carried=OX residue=on
OX  0 T-melt=2327 h-fus=1.08949e6 cp-solid=1360
```

The first line names the phase type. Each further line is a material:

- its **name**;
- its number of **injection groups**: each group is one population of the material (one family), fed by its own
  copy of the inlet table ([Several families](reference/boundary-conditions.md#several-families));
- its constants as `key=value`, in any order. ATLAS writes the whole list, with 0 for those that are not given.

A material with **0 groups** is never injected: its parcels are only born, as the burnout residues of a drop that
carries it ([The burnout residue](../theory/combustion.md#the-burnout-residue)) or as the births a coupled solver adds
([Coupling](../development/coupling.md)). It keeps its own zone of `properties.dat` and its own output files. The
log says so: `0 groups -- its parcels are born only`.

A model on a line (`combustion=Beckstead`) stops the run, as does a constant given twice.

!!! warning "Files and keys of earlier versions"
    `INPUT/<prefix>models.txt` and the section `[IGLOO-Properties]` stop the run. Run ATLAS again and remove the first;
    for the second, the log gives each key's new name.

## Families and materials

A **family** is one injection group of one material. The families take the materials in the order of the phase file:

```text
condensed-dispersed
A 1
B 2
```

Here family 1 is material A, and families 2 and 3 are material B. Each family has its own Eulerian field
(`euler<fam>.tec`). Its inlets come from its own copy of the boundary table, or from the single copy that feeds every
family ([Several families](reference/boundary-conditions.md#several-families)).

## Constants and tabulated properties

A material's properties come from two places:

```mermaid
flowchart LR
    keys["constants<br/>input.ini, or the phase file"]
    table["properties.dat<br/>one zone per material,<br/>columns against T"]
    mat(("a material's<br/>properties"))
    keys --> mat
    table --> mat
```

- **`INPUT/properties.dat`**, one table per material in temperature, written by ATLAS. Heat capacity, density and
  enthalpy always come from it, and any other property may
  ([The property table](reference/phase-format.md#the-property-table)).
- **constants**, one per material, for the properties the table does not give: in `input.ini`, or on the material's
  line of the phase file ([Material Constants](configure/constants.md)).

!!! warning "Tables and materials match by order"
    Zone *i* of `properties.dat` belongs to the material on line *i* of `phase.txt`; the zone's title is not read.
    ATLAS writes both in the same order. A hand-edited `phase.txt` with an old `properties.dat` silently swaps
    the properties of two materials. IGLOO stops only when the zone count and the material count differ.

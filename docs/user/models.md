# Materials & Models

`input.ini` says **which models** each material runs. Its **constants** come from `input.ini` too, or from the
material's line in the phase file, which ATLAS writes:

```mermaid
flowchart LR
    M["[IGLOO-Physics]<br/>the models: one word for all<br/>the materials, or one each"]
    C["[IGLOO-Phase], [IGLOO-Combustion], ...<br/>the constants: one value per material"]
    L["phase.txt<br/>one line per material:<br/>its constants"]
    P(("a material"))
    M --> P
    C -- "wins" --> P
    L --> P
```

The physics of each model is in the [Theory Guide](../theory/index.md). Some constants may also be a column of the
property table: [Material Properties](properties.md).

---

## The models of each material

The keys of `[IGLOO-Physics]` take **one word for all the materials, or one per material**, in the order of the
phase file. `drag`, `heat-transfer`, `evaporation-blowing` and `body-accel` are the same for every material:

```ini
[IGLOO-Physics]
drag           = Schiller-Naumann
heat-transfer  = Ranz-Marshall
combustion     = Beckstead none      ; the first material burns
carry          = constant none       ; and carries the second,
solidification = off on              ; which freezes
```

- A material's word holds for all its groups. Words beyond the materials are ignored, with a warning; too few stop the
  run.
- One word for all the materials does not make a material with **0 groups** burn or carry. A word of its own does.
- To give the groups of one substance different models, write it as several materials with different names.

---

## Where a constant comes from

| `input.ini` | Line of the phase file | IGLOO takes |
| :--- | :--- | :--- |
| a value | 0 or missing | the value of `input.ini` |
| `-` or missing | a value | the value of the line |
| a value | a value | the value of `input.ini`, **with a warning** that gives both |
| `-` or missing | 0 or missing | nothing: **the run stops** if a model of the material needs it |

In `input.ini` each constant takes **one value per material**; `-` leaves a material to its line (or to the table):

```ini
[IGLOO-Solidification]
T-melt = - 2327       ; the first from the phase file, the second from here
```

!!! warning "0 in the two files"
    In `input.ini` 0 is a value; on the line it means "not given". A constant that must be 0, such as `q-comb` or
    `beta-part`, goes in `input.ini`. For the words, `none` (`carried`) and `off` (`residue`) are the 0.

- A material takes only the constants of the models it runs. The others may be there: ATLAS writes them all.
- The constants have no hidden defaults, except those the tables below give.
- The log lists each constant given, with the file it comes from.
- A key that is no constant of its section, or a value that is not one finite number in its range, stops the run.

---

## The phase file

```text
condensed-dispersed
A   1 q-comb=1000000 K-burn=2.0e-6 n-burn=1.8 X-eff=0.5 beta-part=0.3 T-ign=550 share=0.2 yield=1.889441 carried=OX residue=on
OX  0 T-melt=2327 h-fus=1.08949e6 cp-solid=1360
```

The first line names the phase type. Each further line is a material:

- its **name**;
- its number of **injection groups**: each group is one population of the material (one family), fed by its own
  copy of the inlet table ([Several families](boundary-conditions.md#several-families));
- its constants as `key=value`, in any order. ATLAS writes the whole list, with 0 for those that are not given.

A material with **0 groups** is never injected: its parcels are only born, as the burnout residues of a drop that
carries it ([The burnout residue](../theory/combustion.md#the-burnout-residue)) or as the births a coupled solver adds
([Coupling](../development/coupling.md)). It keeps its own zone of `properties.dat` and its own output files. The
log says so: `0 groups -- its parcels are born only`.

A model on a line (`combustion=Beckstead`) stops the run, as does a constant given twice.

!!! warning "Files and keys of earlier versions"
    `INPUT/<prefix>models.txt` and the section `[IGLOO-Properties]` stop the run. Run ATLAS again and remove the first;
    for the second, the log gives each key's new name.

---

## Drag and heat

Set once for every material, in `[IGLOO-Physics]`:

| Key | Values | Theory |
| :--- | :--- | :--- |
| `drag` | `Stokes`, `Schlichting`, `Schiller-Naumann`, `Morsi-Alexander`, `Wen-Yu`, `Newton`, `Chang`, `Clift-Gauvin`, `Putnam`, `Henderson`, `Crowe`, `Hermsen`, `Carlson-Hoglund`, or `NoDrag` (no momentum exchange) | [Drag](../theory/drag.md) |
| `heat-transfer` | `Ranz-Marshall`, `Kavanau-Drake`, `JAXA1`, `JAXA2`, `JAXA3`, `JAXA4`, or `NoHeat` (no convective heat) | [Heat Transfer](../theory/heat.md) |

The radiative exchange is switched on by a material's emissivity ([Material Properties](properties.md)).

---

## Evaporation

| Key of `[IGLOO-Physics]` | Values (default) | Meaning |
| :--- | :--- | :--- |
| `evaporation` | `none`, `d2-law`, `CEM`, `CEM-B`, `ASM`, `TC` (`none`) | the evaporation model |
| `evaporation-interface` | `VLE`, `LK` (`VLE`) | the surface state: equilibrium, or Langmuir–Knudsen non-equilibrium |
| `liquid-conduction` | `ITC`, `P2T` (`ITC`) | a uniform temperature inside the drop, or a parabolic profile |
| `boiling` | `clamp`, `ZGR` (`clamp`) | above the boiling point: cap the gas-side model, or the Zuo–Gomes–Rutland boiling branch |
| `evaporation-blowing` | `none`, `LK` (`none`) | the Stefan-blowing reduction of the convective heat, the same for every material |

| Constant of `[IGLOO-Evaporation]` | Unit | Needed by |
| :--- | :---: | :--- |
| `boiling-temperature` (or `Tboil`) | K | evaporation |
| `boiling-pressure` | Pa | none: the pressure of `boiling-temperature`, 101325 when not given |
| `lewis-number`, `vapour-mass-fraction` (far field) | – | evaporation |
| `vapour-molar-mass` | kg/kmol | evaporation, or the column `Mv` |
| `vapour-specific-heat` | J/(kg K) | evaporation, or the column `Cpv` |
| `alpha-e`, the accommodation coefficient | – | `evaporation-interface = LK` |

Evaporation also needs `latent-heat`, and `P2T` needs `k-liq` and `mu-liq`
([Material Properties](properties.md#constants-of-the-properties)). Theory: [Evaporation](../theory/evaporation.md).

Setup stops the run on `evaporation-interface = LK` with the d²-law (which does not use the surface state), and on
`P2T` or `ZGR` on a material that does not evaporate.

---

## Breakup

`breakup` in `[IGLOO-Physics]` picks the model; `[IGLOO-Breakup]` or the line may give its constants, all optional:

| Model | Constants (default) |
| :--- | :--- |
| `Pilch-Erdman` | `Cd` (1.0), `B` (0.116) |
| `Reitz-Diawakar` | `WeBag` (6), `Cb` (π), `Cstrip` (0.5), `Cs` (20) |
| `Reitz-KHRT` | `B0` (0.61), `B1` (20), `Ctau` (1), `CRT` (0.1), `mShedLim` (0.03), `WeLimit` (6) |
| `TAB` | `Comega` (8), `Cmu` (5), `WeCrit` (6), `method` (2; 1 the chi-square law, 2 Rosin–Rammler), `n` (3.5) |
| `ETAB` | `k1` (0.2222), `k2` (0.2222), `WeCrit` (6), `WeTrans` (80), `Comega` (8), `Cmu` (5) |

`WeCrit` is the critical Weber number as written. `Comega`, `Cmu` and `WeCrit` go to the model the material runs, TAB
or ETAB. A constant that the material's model does not read is reported by a warning. The log prints the full set of
each breaking material.

A breaking material needs its surface tension `sigma` and its viscosity `mu-liq`
([Material Properties](properties.md#constants-of-the-properties)). Theory: [Breakup](../theory/breakup.md).

---

## Burning

`combustion` in `[IGLOO-Physics]`:

- `Beckstead`: the $d^n$ law of a burning metal drop;
- `direct`: the $d^2$ law of a drop that vaporises at its burning temperature and burns in the gas;
- `none` (the default).

Theory: [Metal Combustion](../theory/combustion.md). The constants are in `[IGLOO-Combustion]`, or on the line:

| Constant | Meaning | Needed by |
| :--- | :--- | :--- |
| `q-comb` | heat of reaction per kg burnt [J/kg]; 0 only in `input.ini` | both models |
| `T-burn` | burning temperature [K] | `direct` |
| `K-burn` | burn-rate coefficient at `X-eff` = 1 [m^n/s] | `Beckstead` |
| `n-burn` | diameter exponent $n$, between 0 and 3 | `Beckstead` |
| `X-eff` | effective oxidizer mole fraction, (0, 1] | `Beckstead` |
| `T-ign` | ignition temperature [K] | `Beckstead` |
| `beta-part` | the share of the heat of reaction that heats the drop, [0, 1] | `Beckstead` |
| `d-stop` | diameter [m] at which burning stops and the drop stays | none: the drop burns out |
| `d-burnout` | diameter [m] at which a burning drop is handed whole to the gas; to compare with ICE, give it to both solvers, at about 0.1 of the injected diameter | none: the built-in burnout mass |
| `d-gen` | diameter [m] of the drops the material's generated mass is born with in another phase (a coupler reads it) | a coupler |

`direct` takes its latent heat from the `Lv` column of `properties.dat` at the burning temperature, else from
`latent-heat`. The log prints the value it uses.

Setup stops the run on:

- burning together with breakup or solidification on one material (burning with evaporation drops evaporation, with
  a warning);
- `d-stop` and `d-burnout` both above 0 (0 in `input.ini` cancels the one of the line).

---

## A carried material

A `Beckstead` drop can keep part of what it burns into: an aluminium drop and its alumina cap, say. `carry` in
`[IGLOO-Physics]` is `none` (the default), `constant` (a constant share of the product formed) or `Gallier21` (the
share of Gallier's deposition law). Its constants are in `[IGLOO-Combustion]`, or on the line:

| Constant | Meaning | Needed by |
| :--- | :--- | :--- |
| `carried` | the carried material: the name of a 0-group line of the phase file | both |
| `yield` | kg of product formed per kg burnt (1.889441 for aluminium to alumina); ATLAS takes it from the reaction | both |
| `share` | the part of the product formed that the drop keeps, (0, 1] | `constant` (`Gallier21` ignores it, with a warning) |
| `carried-0` | the carried mass fraction of the injected particle, [0, 1) | none: 0 |
| `residue` | `on`: the carried material becomes a parcel of its own at burnout; `off`: it goes to the gas | none: `off` |
| `d-residue` | the residue's diameter [m], with the mass flow kept; 0: one residue per drop | none: 0 |

Theory: [A drop that carries what it forms](../theory/combustion.md#a-drop-that-carries-what-it-forms).

The carried material has 0 groups, does not burn, evaporate or break up (give each material its own word if the
others do), and may freeze. A burning material whose line gives `carried` while `carry` is `none` is reported by a
warning: its drops carry nothing.

Setup stops the run on:

- `carry` on a material that does not burn with `Beckstead`, or beside `d-stop`;
- a `carried` that is no 0-group material, or one that burns, evaporates or breaks up;
- a varying `Cp` or `Density` of either material, or a relative enthalpy table (a carrying material needs the
  absolute datum, [Material Properties](properties.md#the-enthalpy-datum));
- `d-residue` above 0 without `residue = on`.

---

## Solidification

A molten drop that freezes: `solidification = on` in `[IGLOO-Physics]` (`off` by default). Its constants are in
`[IGLOO-Solidification]`, or on the line:

| Constant | Meaning | |
| :--- | :--- | :--- |
| `T-melt` | melting temperature [K] | required |
| `h-fus` | heat of fusion [J/kg] | required |
| `cp-solid` | heat capacity of the solid [J/(kg K)] | required |
| `T-nuc` | nucleation temperature [K], below `T-melt` | not given or 0: 0.8 `T-melt` |
| `rho-solid` | density of the solid [kg/m³] | not given or 0: the liquid's |

ATLAS takes the first three from its thermodynamic database when it has both the liquid and the solid.

The `Cp` and `Density` of `properties.dat` are the liquid's. A solidifying material may break up (while liquid) but
not evaporate or burn; setup stops the run on either. Theory:
[Solidification](../theory/solidification.md).

For alumina the NIST-JANAF tables give $T_m$ = 2327 K, $h_\mathrm{fus}$ = 1.09 MJ/kg, $c_l$ = 1.89 kJ/(kg K) and
$c_s$ = 1.36 kJ/(kg K) at the melting point. The default `T-nuc` is a nominal undercooling: set it from data.

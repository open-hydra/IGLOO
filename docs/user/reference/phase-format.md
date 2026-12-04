# Phase & Property Files

The exact layouts of `INPUT/phase.txt` and `INPUT/properties.dat`. Start from
[Phase & Material Data](../phase.md).

## The phase file { #phase-file-format }

| Line | Holds |
|---|---|
| first | the type of the phase, `condensed-dispersed` |
| each further line | a material: `<name> <groups>`, then its constants as `key=value`, in any order |

The constants are the keys of `[IGLOO-Phase]`, `[IGLOO-Evaporation]`, `[IGLOO-Combustion]`, `[IGLOO-Solidification]` and
`[IGLOO-Breakup]` in the [Parameter Registry](registry.md), without the alias `Tboil`. 0 means "not
given", as a missing key does; for the words it is `none` (`carried`) and `off` (`residue`).

The run stops on:

- a word that is not `key=value`, an unknown key, or a constant given twice;
- a value that is not one finite number in its range;
- a model (`combustion=Beckstead`): the models are in `[IGLOO-Physics]`;
- a constant [beside its column](../configure/constants.md#a-constant-beside-its-column) of the property table.

## The property table

`INPUT/properties.dat`:

One zone per material, in the order of the phase file. Every zone covers the same temperatures, one row per
integer kelvin from $T_\mathrm{min}$ to $T_\mathrm{max}$. The first line with `VARIABLES` names the columns:

```text
VARIABLES = "Temperature", "Cp", "Density", "Enthalpy", "Psat", "Lv", "Mv", "Cpv", "Sigma", "Viscosity", "Conductivity", "Emissivity"
```

| Column | Unit | |
| :--- | :---: | :--- |
| `Temperature` | K | first; the nodes |
| `Cp` | J/(kg K) | required |
| `Density` | kg/m³ | required; the liquid's for a solidifying material |
| `Enthalpy` or `Enthalpy_abs` | J/kg | required, exactly one ([below](#the-enthalpy-datum)) |
| `Psat` | Pa | evaporation: the saturation pressure |
| `Lv`, `Mv`, `Cpv` | J/kg, kg/kmol, J/(kg K) | evaporation, with `Psat`: latent heat, vapour molar mass (constant), vapour heat capacity. `Lv` alone serves `combustion=direct` |
| `Sigma`, `Viscosity` | N/m, Pa s | breakup: surface tension and liquid viscosity |
| `Conductivity` | W/(m K) | `liquid-conduction = P2T`: the liquid conductivity |
| `Viscosity` | Pa s | also `P2T` on a material that does not break |
| `Emissivity` | – | radiation, any material |

After `Temperature` the columns may come in any order, in upper or lower case. A column that is constant in
temperature is a constant; one that varies is a table, linear between the nodes. Outside the table the density and
every optional column hold their end values, and the enthalpy continues its first and last segments. A column of
zeros counts as absent.

Where each column is read:

- `Psat`, `Lv`, `Cpv`, `Sigma`: at the drop's temperature, in every evaluation.
- `Conductivity`: at the drop's mean temperature.
- `Viscosity` under `P2T`: at the surface temperature (the breakup still uses the mean temperature).
- `Emissivity`: at the temperature of each radiative term, the particle's or, under `P2T`, the surface's.
- `Lv` for `direct`: once, at the burning temperature.

ATLAS writes `Psat`, `Lv`, `Mv` and `Cpv` from a liquid/vapour pair of its database (`[GPB-Phase*] psat-vapour`), so
that the latent heat is the slope of the saturation curve; zeros for a material without a pair. For a tabulated `Lv`
the material's single latent-heat value is `Lv` at 298.15 K.

With a varying `Cp` the parcel's state is its enthalpy, read back to a temperature through the same table, so the
table may start at any temperature ([Governing equations](../../theory/governing-equations.md#the-property-tables)). A
solidifying material keeps the temperature as its state and uses the table's chord as its liquid heat capacity.

The setup log prints, per material, which columns it uses (`p_sat tabulated from properties.dat ...`,
`vapour data tabulated ...`) and warns about a non-zero column that no model of the material reads.

### The enthalpy datum

The enthalpy column carries a datum:

- `Enthalpy` is **relative**: $c_p T$, or the integral of $c_p$ from $T_\mathrm{min}$;
- `Enthalpy_abs` is **absolute**: the formation enthalpy is included (a thermo table, or a constant $c_p$ with
  `[GPB-Phase*] h0`).

For a constant $c_p$ IGLOO keeps the offset $h_\mathrm{off} = h(T_\mathrm{min}) - c_p T_\mathrm{min}$ (0 for a relative
table) and credits the gas with mass at $c_p T + h_\mathrm{off}$. The datum matters only when mass goes to a gas solver
whose energy is absolute (hydra): a relative table then leaves the coupler to fix the level. A carrying material
needs an absolute table, since its parcel holds two materials, each on its own datum
([Energy](../../theory/combustion.md#energy-the-absolute-datum-and-the-streams)). The log prints each material's datum.

### Checks at setup

??? note "What stops the run"
    **Any table**

    - no `VARIABLES` line, or a first column other than `Temperature`;
    - `Cp`, `Density` or an enthalpy column missing; a column named twice; both `Enthalpy` and `Enthalpy_abs`;
    - a row without a number for every column, text after the last row, or a zone whose `I=` differs from its rows;
    - rows not on consecutive integer kelvins (to $10^{-6}$ K);
    - a value that is not finite; a density or $c_p$ that is not positive;
    - an enthalpy that does not rise with $T$ or disagrees with $c_p$ (a constant $c_p$: $h = c_p T + h_\mathrm{off}$
      on every row; a varying one: the trapezoid sum); a relative table of constant $c_p$ with an offset;
    - a zone count that differs from the material count, or zones on different temperatures.

    **`Psat`, of an evaporating material**

    - a negative pressure, one that falls with $T$ (equal neighbours are accepted), or a constant one;
    - `boiling-temperature` outside $[T_\mathrm{min}, T_\mathrm{max} - 1]$;
    - $p_\mathrm{sat}$(`boiling-temperature`) more than a factor 2 from `boiling-pressure`: a unit slip or a wrong
      liquid/vapour pair (a database curve sits within a few percent).

    **`Lv`, `Mv`, `Cpv`, of an evaporating material**

    - a column zero on some rows only, a negative value, or an `Mv` that changes between rows;
    - any of them without a valid `Psat` column;
    - an `Lv` whose Clausius–Clapeyron slope at `boiling-temperature` is more than a factor 2 from the `Psat`
      column's (`Lv` in kJ/kg is a factor 1000 off).

    **`Sigma`, `Viscosity`, `Conductivity`, `Emissivity`**

    - a column zero on some rows only, or a value that is not positive;
    - a breaking or `P2T` material with neither the column nor the constant.

    **A column with its constant**: [Material Constants](../configure/constants.md#a-constant-beside-its-column).

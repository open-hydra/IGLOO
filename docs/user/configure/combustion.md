# Combustion

## Burning

`combustion` in `[IGLOO-Physics]`:

- `Beckstead`: the $d^n$ law of a burning metal drop;
- `direct`: the $d^2$ law of a drop that vaporises at its burning temperature and burns in the gas;
- `none` (the default).

Theory: [Metal Combustion](../../theory/combustion.md). The constants are in `[IGLOO-Combustion]`, or on the line:

| Constant | Meaning | Needed by |
| :--- | :--- | :--- |
| `q-comb` | heat of reaction per kg burnt [J/kg]; 0 only in `input.ini` | both models |
| `T-burn` | burning temperature [K] | `direct` |
| `K-burn` | burn-rate coefficient in pure oxidiser [m^n/s] | `Beckstead` |
| `n-burn` | diameter exponent $n$, between 0 and 3 | `Beckstead` |
| `T-ign` | ignition temperature [K] | `Beckstead` |
| `beta-part` | the share of the heat of reaction that heats the drop, [0, 1] | `Beckstead` |
| `d-stop` | diameter [m] at which burning stops and the drop stays | none: the drop burns out |
| `d-burnout` | diameter [m] at which a burning drop is handed whole to the gas; to compare with ICE, give it to both solvers, at about 0.1 of the injected diameter | none: the built-in burnout mass |
| `d-gen` | diameter [m] of the drops the material's generated mass is born with in another phase (a coupler reads it) | a coupler |

`direct` takes its latent heat from the `Lv` column of `properties.dat` at the burning temperature, else from
`latent-heat`. The log prints the value it uses.

`Beckstead` burns at `K-burn` $X$, with $X = \sum_s w_s X_s$ the effective oxidiser mole fraction of the gas around the
parcel. A coupler that gives IGLOO the species of the gas (hydra) gives each material the weights $w_s$ of its
reaction's oxidisers; where the gas holds no oxidiser the parcels do not burn. IGLOO alone takes $X = 1$. The constant
`X-eff` was removed and stops the run: a `K-burn` tuned together with it must be multiplied by it.

Setup stops the run on:

- burning together with breakup or solidification on one material (burning with evaporation drops evaporation, with
  a warning);
- `d-stop` and `d-burnout` both above 0 (0 in `input.ini` cancels the one of the line).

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

Theory: [A drop that carries what it forms](../../theory/combustion.md#a-drop-that-carries-what-it-forms).

The carried material has 0 groups, does not burn, evaporate or break up (give each material its own word if the
others do), and may freeze. A burning material whose line gives `carried` while `carry` is `none` is reported by a
warning: its drops carry nothing.

Setup stops the run on:

- `carry` on a material that does not burn with `Beckstead`, or beside `d-stop`;
- a `carried` that is no 0-group material, or one that burns, evaporates or breaks up;
- a varying `Cp` or `Density` of either material, or a relative enthalpy table (a carrying material needs the
  absolute datum, [The enthalpy datum](../reference/phase-format.md#the-enthalpy-datum));
- `d-residue` above 0 without `residue = on`.

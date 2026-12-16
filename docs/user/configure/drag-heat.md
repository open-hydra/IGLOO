# Drag, Heat & Radiation

## Drag and heat transfer

Both are required. They are set once for every material, in `[IGLOO-Physics]`:

| Key | Values | Theory |
| :--- | :--- | :--- |
| `drag` | `Stokes`, `Schlichting`, `Schiller-Naumann`, `Morsi-Alexander`, `Wen-Yu`, `Newton`, `Chang`, `Clift-Gauvin`, `Putnam`, `Henderson`, `Crowe`, `Hermsen`, `Carlson-Hoglund`, or `NoDrag` (no momentum exchange) | [Drag](../../theory/physics/exchange/drag.md) |
| `heat-transfer` | `Ranz-Marshall`, `Kavanau-Drake`, `JAXA1`, `JAXA2`, `JAXA3`, `JAXA4`, `Stokes` (Nu = 2, conduction only), or `NoHeat` (no convective heat) | [Heat Transfer](../../theory/physics/exchange/heat.md) |

## Radiation

A material with an `emissivity` above 0 exchanges heat with the local gas as a grey body. Give it in `[IGLOO-Phase]`,
on the material's line of the phase file, or as the `Emissivity` column of the property table
([Constants of the properties](constants.md#constants-of-the-properties)).

ICE models the same exchange with the constant of the same name. The phase files of a hydra case that
runs both solvers give it to both; a value in `input.ini` goes in each solver's section.

## Body acceleration

In `[IGLOO-Physics]`, the same for every material:

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `body-accel` | `0 0 0` | a uniform body acceleration $g_x\ g_y\ g_z$ [m/s²], gravity for instance |

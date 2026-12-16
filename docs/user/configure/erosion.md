# Wall Erosion

Add an `[IGLOO-Erosion]` section and every parcel that hits a wall erodes it. IGLOO writes the erosion of each wall
face to `OUTPUT/wall.tec`. Without the section nothing erodes and no file is written. The laws:
[Wall Erosion](../../theory/physics/erosion.md).

Which faces are walls: the dispersed-phase wall (code 301), a chimera face toward a block of another phase (104),
and a connection toward another phase with no partner cell (103). See
[Walls and outflows](../boundaries/symmetry-walls.md#walls-and-outflows).


## The keys

Each constant takes **one value per material**, in the order of the phase file. A material uses the values of its
own model; give any number for a key its model does not use. The keys are case-sensitive: `K` is Oka's, `k`
Neilson–Gilchrist's.

| Key | Model | Meaning | Required |
| :--- | :--- | :--- | :--- |
| `model` | | one word per material: `Oka`, `Neilson-Gilchrist` or `none` (any case). `none` erodes nothing, but its flux still counts | yes |
| `wall-density` | | $\rho_w$ [kg/m³], one value for every wall | yes, > 0 |
| `Hv`, `a`, `b` | Oka | the wall's Vickers hardness [GPa] and load relaxation; one value each | with an Oka material; $H_v$ > 0, $a$ > 0, $b \ge 0$ |
| `K` | Oka | the particle factor [mm³/kg] | > 0 |
| `k1`, `k3` | Oka | the exponents of hardness and diameter | |
| `v-ref`, `D-ref` | Oka | the reference speed [m/s] and diameter [m] | > 0 |
| `k2`, `n1`, `n2` | Oka | the speed and angle exponents: each as a value, or as `<key>-s` and `<key>-q` with `<key>` = s $H_v^q$ | one form each; $k_2$, $n_1$ > 0 |
| `phi`, `epsilon` | Neilson–Gilchrist | the energy of cutting and of deformation per unit eroded mass [J/kg] | > 0 |
| `n` | Neilson–Gilchrist | the angle constant | > 0 |
| `k` | Neilson–Gilchrist | the normal speed below which no deformation erosion occurs [m/s] | ≥ 0 |

## Example

Material A erodes under Oka's law with SiO₂'s constants; material B under Neilson–Gilchrist's.

```ini
[IGLOO-Erosion]
model        = Oka Neilson-Gilchrist     ; material A, material B
wall-density = 1800.0
Hv           = 1.43                      ; the wall, for Oka
a            = 0.05
b            = 1.2
K            = 65.0 0                    ; A: Oka's K [mm^3/kg]
k1           = -0.12 0
k2-s         = 2.3 0                     ; k2 = 2.3 Hv^0.038
k2-q         = 0.038 0
k3           = 0.19 0
n1-s         = 0.71 0                    ; n1 = 0.71 Hv^0.14
n1-q         = 0.14 0
n2-s         = 2.4 0                     ; n2 = 2.4 Hv^-0.94
n2-q         = -0.94 0
v-ref        = 104.0 0
D-ref        = 326.0e-6 0
phi          = 0 4841625.9               ; B
epsilon      = 0 11354975.3
n            = 0 5.0
k            = 0 20.0                    ; B: the threshold speed [m/s]
```

Setup stops the run on an unknown model word, a key whose number of values is not the number of materials, a
missing constant of a model in use, `k2`, `n1` or `n2` given in neither or both forms, a value out of range, a word
where a number is expected, and a wall constant with several values. The log names each material's model and its
constants.

## The wall file

`OUTPUT/wall.tec` has one zone per block face holding a wall cell, the values at the cell centres. First `g-<mat>` of every
material `<mat>`, then `g-ero` and `rdot`:

| Variable | Meaning | Unit |
| :--- | :--- | :---: |
| `g-<mat>` | the incident mass flux | kg/(m² s) |
| `g-ero` | the eroded mass flux of the wall, all materials together: the impacting flow times the erosion law's ratio, summed over the parcels that hit the cell, over its area | kg/(m² s) |
| `rdot` | the recession rate of the wall, `g-ero` over `wall-density` | m/s |

In a time-accurate run ([Time-accurate runs](numerics.md#time-accurate-runs)) a parcel that leaves through a wall cell
at a step's end adds its mass $M$ and $M E$ to that cell, and each output writes `OUTPUT/wall<tag>.tec` with the
same columns as the sums since the previous output over that time, the sum of the steps since then, and the cell's
area: `g-<mat>` = $\sum M/(A\,\Delta t)$, `g-ero` = $\sum M E/(A\,\Delta t)$, means over the interval
$(t_{k-1}, t_k]$ between two outputs, not values at $t_k$. An output with no step since the previous one writes the
previous output's rates again (zeros before the first step). The sums do not depend on the thread count. A restart
from the binary population file continues the window (the file holds it). The speed and the angle of an impact are
those of the step's chord at the crossing, the velocity interpolated linearly along it; after a reflection on a
symmetry plane in the same step (one plane or the two of a corner) the chord goes on from the plane mirrored, so
the impact is the crossing of the trajectory folded by the planes, its velocity interpolated as on any chord. A
parcel whose chord, folded, crosses a face between two cells before it reaches the wall, or reaches it after three
planes, ends with bc 0 and books no impact.

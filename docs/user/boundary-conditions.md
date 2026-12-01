# Boundary Conditions

IGLOO's boundary conditions operate at two levels:

1. **`input.ini` `[BCB-Block*]` and patch sections** — consumed by ATLAS to produce `INPUT/bc.txt`. These define the BC layout in human-readable form.
2. **`INPUT/bc.txt`** — the numeric file that IGLOO reads at run time. One row per boundary face cell, per block — or, for a phase whose materials declare several populations in `phase.txt`, one copy of every block's table per family, in ATLAS's order (mesh block, then material, then population); a file with a single copy feeds every family, any other count is refused at setup. The sixth column is the integer `bcdef` code that selects the BC behavior.

This page documents both levels: the `input.ini` authoring convention and the `bcdef` codes that drive IGLOO's particle integration.

---

## `input.ini` BC Authoring (ATLAS Side)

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

---

## `bcdef` Codes in `INPUT/bc.txt`

The `bc.txt` file has one data row per boundary face cell (one copy of the table per family when the phase has several — see [Several families](#several-families)). Column 6 is the integer `bcdef` code, which decides what happens to a parcel that reaches the face.

The last column is what the code does to the **gas** ghost ring under `gas-order = 2`, a separate question from what it does to a particle: the dual mesh's boundary row straddles the domain face, so the gas sampled there averages an interior node with a ghost node outside the domain. IGLOO fills that ring once per sweep — a linear extrapolation `2q₁ − q₂` on every face, then the bc-aware corrections below, then the axis override and the edge/corner cascade, then the mirror ghosts of symmetry planes (300); then it sets the ghost nodes of connected faces from the connected block's gas (see [Connected faces: the gas ghost ring](#connected-faces-the-gas-ghost-ring)).

| Code | Name | Behavior (particle) | ord2 gas ghost |
|------|------|----------|----------------|
| `101` | Conformal connection | Conformal block interface: the particle continues in the partner block (see [Block Connections](#block-connections-code-101)). An extra data line follows with the partner block/i/j(/k)/face and the four orientation integers. | **Interpolated** — the partner block's gas at the ghost node. |
| `201` | Periodic transport | Translational periodicity: position is shifted by the vector from the exit face center to the partner face center; velocity is unchanged. The partner cell is read from the extra data line. | **Interpolated**, as 101, at the node's periodic image. |
| `102` | Chimera (overset) face | The block overlaps another one: the particle continues in whichever block contains it (see [Chimera faces](#chimera-faces-code-102)); one found in no block leaves the domain there. The record carries the donor cells of the two ghost layers behind the facelet. | **Interpolated** — the overlapping block's gas at the ghost node. |
| `105`, `106` | Cut-overlap face | An owner block cuts another one: 105 is a facelet of the owner on the cut, 106 a facelet of the cut block inside the owner; the records carry a 102's donor payload and the cut itself is in `INPUT/<prefix>cut.txt` (see [Cut-overlap faces](#cut-overlap-faces-codes-105-106)). Read and checked; no parcel is tracked on such a mesh yet: the setup then stops with `IGLOO: boundary code 105/106 (cut-overlap) is not supported by this version`. | — |
| `100` | Unresolved connection | ATLAS's code for a connection or chimera facelet that found no partner or donor; header only. The particle leaves the domain there. | Linear fill. |
| `300` | Symmetry / reflection | Velocity is reflected through the face normal (elastic wall). Grazing impacts ($v_n / \|v\| < 0.02$) slide along the face to prevent micro-bounce skating, set back `graze-standoff` parcel diameters inside the cell; in the corner of two symmetry faces the parcel is set clear of both (`corner-clear`). | **Mirror ghost** — the ghost node is the mirror image of the node one step inside (behind the edge of two planes: the point that puts the centre of the four nodes around the edge on it) and takes the mirrored state, so the sampled `v_n` is 0 over the whole plane and only the velocity along the edge is left on the edge of two planes. Scalars and tangential velocity are even across the plane: where the next node inside lies on the normal (skew below 0.1) the plane takes the value of the fit $a + b\,d^2$ through the two nodes ($d$ the distance from the plane), elsewhere the first node's value. A fitted scalar that is not positive falls back to the first node's value. The nodes on the axis of an axisymmetric mesh keep the axis rule (code 200 below). |
| `200` | Axisymmetric wedge | Position and velocity are rotated by $\pm\Delta\theta$ about the x-axis to fold the particle back into the wedge sector. `face6` (+k) rotates by $-\Delta\theta$; `face5` (-k) by $+\Delta\theta$. $\Delta\theta$ is the wedge angle, computed from the mesh k-layer geometry. | Linear fill; a ghost node on the axis is then overridden: the scalars and the axis-parallel velocity take the value on the axis of the fit $a + b\,r^2$ through the first two cells of the index line (the first cell's value where there is no second cell, where the radius does not grow along the line, or where a fitted scalar is not positive), the velocity normal to the axis is zero. |
| `401` | Inlet (krho) | Injection boundary; mass loading `krho` ≥ 0 per family, the fraction of the flow of the mixture. ATLAS writes column 1 as $k_\rho/(1-k_{\rho,\mathrm{tot}})$ and column 10 as $G$, $k_{\rho,\mathrm{tot}}$ the sum of `krho` over every family of every dispersed phase of the cell and $G$ the sum of the mass fluxes `gp` of its 402/403 records (the gas not included): the particle mass flow is $\dot{m}_p = \frac{k_\rho}{1-k_{\rho,\mathrm{tot}}} (\dot{m}_\mathrm{gas} + G A_\mathrm{cell})$. A 401 line without column 10 (an ATLAS before this rule), or a column 1 or $G$ that is negative or not finite, stops the setup (see [Several families](#several-families)); a family whose column 1 is 0 in a cell pins no parcel there. | Linear fill. |
| `402` | Inlet (mass flux) | Injection boundary; particle mass flow specified as a flux $g_p$ [kg/(s·m²)]: $\dot{m}_p = g_p \cdot A_\mathrm{cell}$. | Linear fill. |
| `403` | Inlet (mass flux variant) | Same as 402, the speed a factor $k_V$ on the gas speed (column 2) and the temperature absolute (column 5). | Linear fill. |
| `411` | Inlet (krho, injection length) | A 401 whose column 2 is the injection length $\delta$ [m] in place of $k_V$: the parcels start at the speed of [The injection length](#the-injection-length-delta); every other column, the mass flow and the checks as 401. | Linear fill. |
| `413` | Inlet (mass flux, injection length) | A 403 whose column 2 is the injection length $\delta$ [m] in place of $k_V$; every other column and the mass flow as 403. | Linear fill. |
| All others | Wall / outflow | The parcel leaves the domain. Its exit position, speed, impact angle, cell face area and the face's code (`bc`) are recorded in `outloc-<mat>.dat`. | `301` — the code ATLAS writes for a dispersed phase at a `type = wall` patch, and therefore the one a gas-solid wall reaches IGLOO as — keeps the linear fill with the interior partner's normal velocity reflected into the ghost (`v_g·n = −v_i·n`): the sampled `v_n` is 0 at the face centres; a non-positive extrapolated scalar falls back to zero-gradient. Every other code, `400` (the box generators' outlet/side tag) included, keeps the linear fill. |

!!! note "Default is wall/outflow"
    Any `bcdef` code not listed above (e.g. 0, 404–407, 420) is treated as a wall or outflow: the particle is removed from the domain at the crossing point. Code `103` (a connection between blocks of different phases) and `104` (a chimera face between blocks of different phases) are header only in a dispersed-phase file, so a particle leaves the domain there.

!!! note "Walls that erode"
    With `[IGLOO-Erosion]` the parcels that leave through a **301**, **104** or partner-less **103** cell erode
    it ([Wall erosion](../theory/erosion.md)); no other code erodes. ATLAS writes a manifold (501) and every
    gas-surface interaction (502–506) as a symmetry (`300`) in a dispersed phase's file — the particle is
    reflected there and nothing erodes — and a solid-propellant grain (502) whose section gives the phase's inlet
    keys as a `401` inlet.

---

## Injection Patches

Injection faces (`bcdef` 401–403, 411 and 413) are the only faces where particles enter the domain.

### Placing the parcels (`[IGLOO-BC]`)

IGLOO places the parcels once, at setup. By default it places them on the inlet faces of `bc.txt`:

| Key | Default | Meaning |
| :--- | :---: | :--- |
| `ds` | `0` | the spacing of the parcels on the inlet [cm]. `0`: one parcel at the centre of each inlet cell. Above 0: a hexagonal packing at that spacing, with every inlet cell the packing misses given one parcel ([Injection](../theory/injection.md)). Column 9 of `bc.txt` overrides it cell by cell |
| `ds-degen` | `0` | skip inlet cells smaller than this [cm] (collapsed cells at edges); 0 is off |
| `fsample` | `1` | with one parcel per cell, use only every `fsample`-th inlet cell |

`[IGLOO-General] mdot-max` caps the mass flow of one parcel, so that a heavily loaded cell gets more parcels.

Giving any of `x`, `y`, `z` places the parcels at those points instead, and ignores the inlets:

| Key | Meaning |
| :--- | :--- |
| `x`, `y`, `z` | the injection points [m], one value or a list |
| `mdot` | the mass flow of each parcel [kg/s] |
| `diam` | the diameter of each parcel [m] |
| `temp0` | the initial temperature [K]; default: the gas temperature where the parcel starts |
| `up`, `vp`, `wp` | the initial velocity [m/s] |

### What each parcel takes from its cell

A parcel takes its loading, velocity and temperature columns from the cell it starts in: the injection cell that placed it whenever that cell's containment test holds its point, also on an edge two injection cells share, and otherwise the cell the search finds. A parcel whose injection point no cell holds is not integrated, and the run log counts such parcels once per sweep: `[WARNING] N parcel(s) whose injection point no cell holds: not integrated`.

Per-cell injection properties stored in `bc.txt` columns (after the `bcdef` column) are:

| Column | Quantity |
|--------|---------|
| 1 | $k_\rho/(1-k_{\rho,\mathrm{tot}})$ (401, as ATLAS writes it) or mass flux `gp` [kg/(s·m²)] (402/403) |
| 2 | Particle velocity fraction $k_V = \|v_p\| / \|u_g\|$ (401/403); the absolute speed [m/s] (402); the injection length $\delta$ [m] (411/413) |
| 3 | Flow angle α (in-plane inclination from mesh normal) |
| 4 | Flow angle β (out-of-plane) |
| 5 | Initial temperature $T_p$ [K] |
| 6 | Particle radius $r_p$ [m]: the diameter $2r_p$ of a Dirac, the mean of a Normal or LogNormal, the size parameter $x_0$ of a Rosin–Rammler law; unused by a size-distribution file |
| 7 | Width $\sigma_p$: the diameter standard deviation [m] of a Normal or LogNormal, the spread $n$ of a Rosin–Rammler law; $\sigma_p \le 0$ turns a law name into a Dirac; unused by a size-distribution file |
| 8 | Size distribution: a law name — `Dirac`, `Normal`, `LogNormal`, `RosinRammler` (any case) — or the path of a size-distribution file; absent → Dirac |
| 9 | Per-cell injection spacing override `ds` [m] (0 → use global `[IGLOO-BC] ds`) |
| 10 | 401 and 411 only: $G$, the sum of the mass fluxes `gp` [kg/(s·m²)] of the 402/403 records of the cell over every dispersed phase (required) |

### The injection length $\delta$ {#the-injection-length-delta}

A 411 (413) cell is a 401 (403) whose column 2 is a length $\delta > 0$ [m]: each parcel starts, in place of
$k_V$, at the speed ratio $K = v/U$ that a particle of its own (sampled) diameter, released at rest, reaches over the
distance $\delta$ in the gas of its injection cell under the drag law of `[IGLOO-Models] drag`; $U$ is the gas speed
of that cell, the one $k_V$ multiplies on a 401/403, and the direction is the 401/403 one. The drag gives
$dv/dt = (U - v)/\tau(w)$, $\tau(w) = 4\rho_p d^2/(3 C_d \mathrm{Re}\, \mu_g)$ at the slip $w = U - v$, with
$\mathrm{Re} = \rho_g w d/\mu_g$, the slip Mach number $w/a_g$, the temperature ratio $T_p/T_g$ ($T_p$ the parcel's
injection temperature) and $\rho_p$ the density of its injection mass at $T_p$ (the material's table, or its mixture
with the carried material at injection or with a frozen fraction); with $C_d = 24/\mathrm{Re}$,
$\tau = \rho_p d^2/(18\mu_g)$ and $-\ln(1 - K) - K = \delta/(U\tau)$. IGLOO integrates
$dx/dW = U (1 - e^{-W})\, \tau(U e^{-W})$ in $W = -\ln(1 - v/U)$ by composite Simpson on panels of 0.05, bisects
(60 steps) the panel where $x$ reaches $\delta$, and gives $K = 1 - e^{-W}$; $K = 1$ when $W$ reaches 40 first
(a 1 µm particle over a centimetre, for example). The setup log counts the cells once:
`[IGLOO] injection length delta (codes 411/413) on N inlet cells: ...`. A parcel whose cell gas speed is 0 or
not finite takes $K = 1$ without a march (the limit $U \to 0^+$, where the relaxation length $U\tau$ vanishes: the
parcel leaves at the gas speed, 0, or carries the non-finite gas state on as a 401 with $k_V = 1$ would); the run log
counts those parcels once per sweep: `[IGLOO] N parcel(s) of a 411/413 inlet given the speed ratio 1, no march over
delta: ...`. A ratio that is not finite at a finite gas speed above 0 (no finite relaxation time: a zero gas
viscosity, a zero diameter, a non-finite gas density; also a negative march step, a drag law giving $C_d < 0$) is a defect, not a state to carry on: the run stops
(`IGLOO: the speed ratio over delta is not finite: inlet 411 of block b face f cell (m,n), family c, parcel diameter
d m, delta δ m, gas speed U m/s`, the gas density, viscosity, temperature, γ and the particle density printed first;
under MPI every rank is aborted after the parcel loop). A column 2 that is not a finite number above 0 stops the
setup (`IGLOO: bc.txt 411/413 inlet: field 2 (delta) must be a finite number > 0`, the record, block, face, cell and
the field printed first), and so does a 411/413 cell under `drag = NoDrag`
(`IGLOO: bc.txt 411/413 inlet: the speed over delta needs a drag law (drag = NoDrag)`). Verified by
`test_injection_ratio`, `test_bc_families` and the `inlet-delta`, `inlet-delta-u0`, `refuse-bc-delta-negative`,
`refuse-bc-delta-zero`, `refuse-bc-delta-nan`, `refuse-delta-nodrag` and `stop-delta-march-nonfinite` cases (see
[Injection](../vv/injection.md#inlet-lattices)).

For a burning material with an oxide fraction at injection (`carried-0`), the loading (column 1) and the size
columns (6–8) describe the whole particle, metal and oxide, its diameter the equal-volume sphere of both
([Carried material at injection](../theory/combustion.md#carried-material-at-injection)).

The line is split on blanks and tabs (a `normal,` direction token keeps its comma, which is accepted); a
line of 512 characters or more and a token of 256 or more are refused. The laws and their CDFs are
listed under [Injection](../theory/injection.md#stochastic-diameter-sampling); every law is the
distribution of the injected **mass flow** over the diameter.

### Size-distribution files

A column-8 token that is not a law name names a file, whatever its shape (`psd`, `size-dist.txt`,
`INPUT/psd.dat`): IGLOO looks for it as written, relative to the case directory (the working directory
of a run), then as `INPUT/` + its file name. A token found under neither name is refused — `IGLOO:
size-distribution file not found` when it holds a `.` or a `/`, `IGLOO: unsupported distribution law`
otherwise (a misspelt law name such as `lognorml`). Keep the table in `INPUT/` and write
`distribution = INPUT/<file>` in ATLAS's inlet section: ATLAS (run in the case directory) and IGLOO
then read the same file.

The file is plain text: blank lines and lines starting with `#`, `!` or `;` are skipped, and every other
line holds exactly two numbers, the particle **radius** $r_k$ [m] and its **mass fraction** $m_k$ (any
scale: IGLOO divides by $\sum m_k$). The radii must be positive and increase strictly, the fractions be
non-negative with a positive sum. The table is a histogram: class $k$ holds its mass uniformly between
the mid-points to its neighbours, the first and last classes extended by half the adjacent spacing (the
first edge floored at $r_1/2$), so the cumulative mass fraction is piecewise linear through the class
edges, and one draw $u$ of the random stream gives the diameter $d = 2r$ with $F(r) = u$. A single data
row is a Dirac at $2r_1$ and draws nothing. The file replaces columns 6 and 7 of the inlet; when column 6
holds a radius outside the table, IGLOO prints one notice. Each distinct path is read once.

```
# particle radius [m]   mass fraction
2.5e-6    0.05
4.0e-6    0.10
1.5e-5    0.35
3.0e-5    0.10
```

Refused at setup, each with an `error stop` naming the defect: the file found under neither name, a data
line that is not two finite numbers, a radius ≤ 0, radii that do not increase, a negative fraction,
fractions summing to 0, no data rows. A size distribution applies to IGLOO's phase only: ICE reads the
first six inlet columns and is monodisperse per family.

### Several families

A family is one population of one material: the `<groups>` of every material line of `phase.txt`, summed, numbered material by material (`famID` = 1, 2, … in phase-file order, populations inside each material). ATLAS writes `<name>-bc.txt` in the same order — for every mesh block, one copy of the block's complete face table per (material, population) — so IGLOO accepts two layouts and tells them apart by the record count:

| Records in the file | Read as |
|---|---|
| one per boundary face cell of every block | one copy: its inlet line feeds **every** family (what ATLAS writes for a single-population phase) |
| the family count × that | one copy per family: copy `c` of each block is family `c` |
| anything else | refused at setup: `IGLOO: bc.txt record count is neither one copy nor one copy per family` (the three counts are printed first) |

With one copy per family, copy 1 tags the face cells, and every later copy must repeat copy 1's header integers and codes record by record — otherwise the run stops with `IGLOO: bc.txt family copies do not repeat the faces of copy 1`. The inlet columns (loading, velocity, direction, temperature, radius, width, law, `ds`, $G$) are then per family. The 401 normalisation over the families is ATLAS's: column 1 carries $k_{\rho,\mathrm{fam}}/(1-k_{\rho,\mathrm{tot}})$, $k_{\rho,\mathrm{tot}}$ summed over every family of every dispersed phase of the cell, and column 10 the fixed mass flux $G$ of the cell, so that $\dot m_p = \mathrm{col}_1\,(\dot m_\mathrm{gas} + G A_\mathrm{cell})$; IGLOO takes both as written, so a one-copy file fed to $F$ families of loading $k_\rho$ holds $k_\rho/(1-F k_\rho)$ (as `tests/tools/bc401.py` writes the fixtures). ATLAS stops on a sum of 1 or more, and IGLOO stops after reading the file on a column 1 or $G$ that is negative or not finite (`IGLOO: bc.txt 401 inlet: krho/(1 - krho_tot) and G must be finite and >= 0`, the cell and the smallest values printed first) and on a 401 line without column 10, written by an ATLAS before the rule (`IGLOO: bc.txt 401 line without G (an ATLAS before the mixture rule): regenerate it`). For 101/201 cells the connection line is read from every copy and the last one is kept (ATLAS writes the same line in each); for a chimera (102) facelet copy 1's payload is kept and every later copy must repeat its donor counts. Verified by `test_bc_families` (one and two blocks) and the `two-fam-bc`, `refuse-bc-copies`, `refuse-bc-copy-order`, `refuse-bc-no-g` and `refuse-krho-negative` cases (see [Injection](../vv/injection.md#two-fam-bc) and [Contracts](../vv/contracts.md#refusals)).

---

## Symmetry Handling (code 300)

The symmetry BC reflects the particle velocity through the outward face normal:

$$v \;\leftarrow\; v - 2(v\cdot\hat{n})\,\hat{n}$$

For grazing impacts ($|v_n|/|v| < 0.02$), the tangential component is preserved and the normal component is zeroed (slide mode), which prevents micro-bounce skating at nearly-parallel trajectories. The parcel is then set back inside the cell by a contact length, the height a parcel pressed onto the plane falls back from before it touches again: `graze-standoff` (`[IGLOO-General]`, default 0.01) parcel diameters, at least 1e-9 m, never more than 1 % of the cell's extent along the normal. The reflections per second of a pressed parcel go about as the inverse square root of that length. In the corner of two symmetry faces the set-back along one normal can leave the parcel beyond the other face; with `corner-clear = on` (the default) it is moved along the face it hit until it stands that length off every symmetry face of its cell. A parcel is dropped after `max-reflections` reflections (default 10000). The three keys are read again from `input.ini` at every sweep.

The impact itself is taken on the step that crossed the face: the cubic through the step's two end states (positions and velocities at its start and end), at its first crossing of the face plane. Position, velocity and time are those of that point: the velocity there points out of the domain, so its image points back in, and the time after the reflection lies within the step, however short the hops (a parcel pressed onto the plane by a body force rebounds in hops shorter than the solver's steps, a step then holding a whole hop). A specular rebound restarts 1e-12 m inside along the normal, a grazing one at the grazing set-back. A step without usable data (no duration, a chord parallel to the face, no outward crossing on the cubic) takes the crossing on its straight chord. Verified by `test_hop_crossing` and the `sym-plane-hop` case.

In addition, on axisymmetric (`bcdef` 200) meshes the point-in-cell test carries the azimuth band: an ODE segment ends when the particle reaches a sector plane, exactly as it ends at any other cell face, and the fold then rotates position and velocity by one sector, back into $[-\Delta\theta/2,\,+\Delta\theta/2]$. A segment therefore never sweeps more than one sector — the run reports `wedge sector folds: N (multi-sector: M)` at the end of `solve` whenever a fold happened, and M is zero by construction (a multi-sector fold can only come from an injection station outside the sector). A sector crossing is not a cell crossing: the stuck-in-cell counter ignores it, and with `print-dcell` set no trajectory row is written for it; without it the fold writes two rows at one time, the state before it and after it (see [Trajectories](using.md#trajectories)).

On such a wedge the gas and the deposited fields live in the **meridian plane**, while the particle's state is Cartesian at its own azimuth $\theta$. IGLOO keeps the two frames consistent in both directions: the gas is evaluated at the particle's $(x, r)$ and its velocity rotated to $\theta$ before it enters the ODE, and every vector the particle deposits — the momentum source $\dot m\,(v_\mathrm{in} - v_\mathrm{out})$ per segment and the eulerian moments $\int v\,|v|\,dt$ — is rotated by $-\theta$ about the axis first, so `source.tec` and `euler<fam>.tec` carry (axial, radial, azimuthal) components in every cell. Both are the identity on the meridian plane ($z = 0$). All of this takes the azimuth origin as the **sector centre** — k-planes at $\mp\Delta\theta/2$, the layout MOSE/ATLAS write — and a wedge laid out otherwise (say $[0, \Delta\theta]$) is refused at mesh import rather than run with every vector rotated by $\Delta\theta/2$. The fold, the sampling and the meridian-frame deposits are verified by the `swirl-wedge`, `swirl-wedge-deposit` and `swirl-wedge-spin` cases ([Geometry & Boundaries](../vv/geometry.md#swirl-wedge)); the off-centre refusal by `infrastructure/refusals/wedge-offcentre`.

---

## Periodic Transport (code 201)

Periodic faces (`bcdef` 201) shift the particle:

$$p \;\leftarrow\; p + (\text{partner face center} - \text{exit face center})$$

Velocity is unchanged. After the shift the integration continues from the partner cell in the partner block, and the trajectory in a new zone: without `print-dcell` the wrap writes two rows at one time, the state before the transport and after it, the second opening the zone; with `print-dcell` set the wrap is a cell crossing, and the first row written after it opens the zone (see [Trajectories](using.md#trajectories)). This mirrors the MOSE translational-periodic convention; rotational periodicity is not implemented.

**Setup and fields.** Every 201 face cell is listed with its partner cell and checked as a 101 cell is (below): the partner block and cell must exist, lie on the partner face, and carry a 201 record that names this cell and this face — a periodic face whose partner face is not periodic stops the run (`IGLOO: a 101/201 connection is not mutual: the partner cell does not name this cell`). The field mollifier then smooths across the pair as across an interior face, the cells next to the two faces being neighbours (see [Field mollification](../theory/mollification.md#block-interfaces-and-periodic-faces)). With `gas-order = 2` a 201 pair shares the dual cells of its face vertices as a 101 interface does (below), across the period: the corners of every 201 face cell are mapped onto the partner cell's through the orientation integers modulo the periodic offset (`IGLOO: 201 orientation disagrees with the partner cells`, `IGLOO: 201 orientation mixes the slab direction on a one-layer mesh`), the ghost nodes of the face sit at the partner cells' centres less the offset, and the fields beside the face are those of the same cells one period away. Verified by `test_bc_families` F8, `test_mollify_blocks` U1d, `test_dual_clip` U3p, the `periodic-y`, `periodic-2d`, `periodic-2d-ord2` and `periodic-2d-ord2-dual` cases, `refuse-periodic-not-mutual`, `refuse-ord2-periodic-orient` and `refuse-ord2-periodic-slab`.

---

## Block Connections (code 101)

Conformal connections (`bcdef` 101) are coincident interfaces between adjacent structured blocks. An extra data line in `bc.txt` gives, for each face cell, its partner cell and the orientation of the partner face: `[block, i, j, k, partner_face, d11, d12, d21, d22]`. On a one-layer (2D) mesh the line carries the same nine integers (`k` = 1, what ATLAS writes) or eight without `k`; IGLOO tells the two apart by the count, and any other count stops the run (`IGLOO: a 101/201 connection line is not 9 integers (8 on a one-layer mesh)`). The same line, and the same reading, belong to a periodic (201) face.

**Setup.** IGLOO lists every 101 face cell with its partner cell and checks the pair: the partner block and cell must exist, the partner cell must lie on the partner face, and its 101 record on that face must name this cell and this face — otherwise the run stops (`IGLOO: a 101/201 connection names a block outside the mesh`, `... names a cell outside its block`, `... is not mutual: the partner cell does not name this cell`). On a one-layer (2D) mesh a 101 or 201 record on face 5 or 6 is refused. With `gas-order = 2` the setup also maps the corners of every 101 face cell onto the partner cell's through the orientation integers, and stops the run when a corner does not map onto a corner of the partner cell or the two lie farther apart than a tenth of the shortest edge of the two cells (`IGLOO: 101 orientation disagrees with the partner cells`), or, on a one-layer mesh, when `d12` or `d21` is non-zero (`IGLOO: 101 orientation mixes the slab direction on a one-layer mesh`); a 201 face cell is mapped the same way, its corners compared with the partner's less the periodic offset (the 201 payloads above).

**Particles.** When a step ends past the face, the cell search looks first in the partner cell the record names, and around it, starting from the point where the step crossed the face (see [Connected faces](#connected-faces-the-particle-search)); only if the partner block does not hold the point does it search the current block and then every other block. The containment tests are inclusive, so a conformal interface leaves no gap between the blocks. The index jump (into the cell the record names) runs only when no block contains the point. With `gas-order = 2` the integration step ends at the block face; a single block ends it there only for a parcel whose gas dual cell lies on the block boundary, the only dual cells where the geometric containment is tested (see [Cell-crossing tracking](../theory/geometry.md#leaving-a-cell)), so for every other parcel the interface is one more crossing of `print-dcell`'s cadence (a row there with `print-dcell = 1`) and, without `print-dcell`, one more segment end (a row there only when the `print-ds` or `print-dtime` limit is reached), and the scatter markers near it keep their times, their interpolated states moving with the step; the source and the eulerian densities are additive over the cut, the eulerian velocity and temperature move at second order in the step (see [Eulerian feedback](../theory/eulerian-feedback.md#source-fields)).

**Fields.** The field mollifier smooths across the interface as across an interior face when both faces are normal to the same index direction; an interface whose two faces are normal to different index directions is smoothed with zero flux, and the setup names it with one warning line per face pair (see [Field mollification](../theory/mollification.md#block-interfaces-and-periodic-faces)). With `gas-order = 2` the two blocks share the dual cells of the face vertices: the ghost nodes of the face sit at the partner cells' centres and hold their gas (see [Connected faces: the gas ghost ring](#connected-faces-the-gas-ghost-ring)), the dual metric is not clipped normal to the face, and a deposit in the dual cell of a face vertex is summed over the blocks that hold the vertex and handed to each block by the octants on its side, so the fields beside the face are those of the same cells as one block (see [Eulerian feedback](../theory/eulerian-feedback.md#source-fields)). The setup prints

```
 [IGLOO] gas-order-2 dual across <codes> faces: N vertex classes, M ghost nodes at partner centres
```

`<codes>` the codes of the faces joined (`101`, `201` or `101 and 201`), N the vertices of the 101 and 201 faces (the vertex columns on a one-layer mesh), each counted once over the blocks and periods that hold it, and M the ghost nodes so placed, one per 101 or 201 face cell of every block.

---

## Chimera faces (code 102)

A chimera face lies inside another block: the two blocks overlap. ATLAS writes, after the facelet's
header, a counts line — the donor counts `n1 n2` of the two ghost layers behind the facelet — and then
`n1 + n2` donor lines, one per donor cell of another block: `block i j k weight` (the weights of each
layer are volume fractions normalised to 1; layer 1 first). With several families the payload is
repeated in every copy of the face table.

IGLOO keeps, for every chimera facelet, the two counts and the layer-1 donors and weights of copy 1
(layer 2 is read and dropped; a facelet whose layer 1 is empty keeps no donor list) and checks the
record: a counts line that is not two non-negative integers, a donor line that is not four integers and
a weight, a donor that is not a cell of another block, a layer-1 list whose weights do not sum to 1
within 1e-6, and a family copy whose counts differ from copy 1's each stop the run at setup. The setup
then prints, when the file holds any chimera, unresolved (100) or header-only 104 facelet,

```
 [IGLOO] chimera facelets: N (M with an empty donor layer, U unresolved (code 100), H header-only 104)
```

counted per facelet (not per family copy).

A particle that leaves a block through a chimera facelet is searched for first in the facelet's layer-1
donor cells, by decreasing weight, then in every block (see [Connected faces](#connected-faces-the-particle-search));
one that no block contains leaves the domain there, a rim exit. Under `gas-order = 2` a chimera face's
ghost nodes hold the overlapping block's gas interpolated at the node (see [Connected faces: the gas
ghost ring](#connected-faces-the-gas-ghost-ring)).

**The overlap's deposits.** The gas solver keeps a complete copy of the overlap in each block, so every
copy that covers a location receives the deposits made there. A particle deposits into the block it is
tracked in, in its deposit cell: the geometry cell at `gas-order = 1`, the gas dual cell at `gas-order = 2`
(the union of its octants inside the block). When the file holds a chimera facelet the setup intersects
every deposit cell with the deposit cells of each other block, exactly (each hexahedron as 24 tetrahedra,
each pair of tetrahedra clipped by the other's planes; at gas order 2 octant by octant): a cell that lies
inside the other block (to a relative 10⁻¹²) gives its deposit to the cells it meets there in proportion to
the volumes it shares with them; a cell the other block's boundary cuts gives them only the part of its
deposit made inside the other block — while the particles are tracked, each segment's deposit in such a cell
is split by the fraction of its chord (cell entry to segment end) that lies inside that block. The setup
prints one line per ordered block pair, and a second when a block's boundary cuts cells of the other,

```
 [IGLOO] chimera overlap: N cells of block b covered by block b'
 [IGLOO] chimera overlap: M cells of block b cut by the boundary of block b'
```

and stops on a cell of non-positive volume (`IGLOO: chimera overlap: a cell with a non-positive volume`) or
on a cell that overlaps the cells of a block by more than its volume (`IGLOO: chimera overlap: the cells of
a block overlap each other`). At the end of `solve`, right after the deposits are summed (over the MPI
ranks too) and before the gas-order-2 reduction and the field mollifier, every deposit cell adds the parts
the other blocks' cells gave it, from a copy of the owner-only fields (so a deposit is mirrored once into
each other covering block, never twice): source amounts times the weight, eulerian densities times the
weight and the ratio of the two deposit cells' volumes, so the amount is preserved. Each sweep prints, per
block, what the overlap added to its source beyond its own deposits — the mirrored deposits and, with the
field mollifier on, what its chimera face cells took from the donor halo (below) —

```
 [IGLOO] chimera overlap: block b mirrored source (mass, momentum, energy): ...
```

and keeps it in `mirrored(b)` (mass per material, momentum, energy), valid like `source` between a
`solve` and the next `reset_state`: the once-counted total of an overlapping mesh is the sum over every
block minus the mirrored totals. For a parent solver that sums its own copies of the overlap, the map
keeps per deposit cell `c` of block `b` (numbered `i + (j−1)·Nx + (k−1)·Nx·Ny` over the deposit cells)
`ovl%blk(b)%n(c)`, 1 plus the number of other blocks that cover a part of it, and `ovl%blk(b)%cov(c)`, 1 plus
the fraction of its volume they cover: weighting each cell by `1/cov(c)` counts each deposit once to the
volume split; the sum over the blocks minus the mirrored totals is the exact once-counted total. Verified by
`chimera-2blk` (coincident cells: each block's fields equal the one-block run on its cells; the mirrored
totals), `chimera-2blk-shift-mollify` and `chimera-2blk-shift3` (block 2 shifted by half and by 0.3 of a
cell: the copies against the shifted box run as one block, the mirrored totals against the deposits made
inside the other block, at both gas orders), `chimera-2blk-shift-ord2` and `test_mollify_blocks` (U-X1–U-X7,
U-T′, U-M).

**Smoothing.** The field mollifier crosses a chimera face through a one-cell halo: each facelet with
layer-1 donors takes their weighted value and volume, and its cell takes the interior-face flux against
them; the donors are not debited, so each block's total changes by what its chimera cells took, and that
exchange joins the block's mirrored totals (see [Field
mollification](../theory/mollification.md#block-interfaces-and-periodic-faces)). Where the overlap's cells
coincide, each block's smoothed fields equal the one-block ones on its cells; where they do not (two
donors per facelet), to the interpolation error of the halo and of the volume split (a deposit taken as
uniform over the cell it is split from). A facelet with an empty layer 1 keeps zero flux. Verified by `chimera-2blk-mollify`, `chimera-2blk-shift-mollify`,
`test_mollify_blocks` (U-M (ii), (iii)) and `test_bc_families` (F6b).

---

## Cut-overlap faces (codes 105, 106)

An owner block H covers part of a block G, and G is cut along H's boundary: every point of the domain belongs to one
cell — a cell of H, an untouched or cut cell of G, or a group. ATLAS's BCB writes the facelets of H on the cut as 105
and the facelets of G inside H as 106, each with the payload of a chimera record (the donor counts of the two ghost
layers, then the donor lines `block i j k weight`, layer 1 first): the donors of a 105 are cells of G (a group's
holder), those of a 106 cells of H or of H's first ghost layer across one face. It writes the cut beside `bc.txt`, in
`INPUT/<prefix>cut.txt`:

```
CUT 1
# a comment line
PAIRS np        then np lines   H G ratio n_coarser
CELLS nc        then nc lines   block i j k class group volume xc yc zc
FACES nf        then nf lines   block d i j k Sx Sy Sz xf yf zf
PIECES npc      then npc lines  Hb Hi Hj Hk Hf Gb Gi Gj Gk Sx Sy Sz xp yp zp
RETIRED nr      then per cell   block i j k nd, and nd lines Hb Hi Hj Hk weight
```

A cell of G is untouched (class 0), cut (1: `volume` its open volume, `(xc, yc, zc)` its open centroid) or retired
(2: wholly inside H). A cut cell with less than half of its volume open is merged with one face neighbour, its
partner: an untouched cell (class 0, its whole volume) or a cut cell with half or more of its volume open (class 1, its
open volume). The two form a group (`group` > 0, ids of the whole file), held by the member with the lower (k, j, i). A face `d i j k` lies between cells `n` and `n + 1` along `d` (`n` the index
written; 0 and N are the block's boundary faces). A piece is the part of one 105 facelet of H inside one cut cell.
A retired cell's donors are cells of H (or of H's first ghost layer across one face) with trilinear weights. The
donors and the pieces of a pair lie in its two blocks: a 105 facelet's donors in G, a 106 facelet's and a retired
cell's in H.

IGLOO reads the 105/106 records as chimera records (copy 1's layer-1 donors kept) and then the cut file, and stops
the setup, with the reason, on: a cut file without 105/106 records or 105/106 records without the cut file; chimera
(102) and cut-overlap records in one file; a version other than `CUT 1`; a line it cannot read; an index out of range;
a cell, face or retired cell listed twice; a class outside 0-2 or a class 0 without a group; a group that is not one
cut cell below half open and one partner (half open or more within 1e-9); a cut cell below half open (beyond 1e-9) in
no group; an open volume outside (0, V] or a partner's volume other than the mesh's (both to 1e-9 relative, V the
cell's volume as IGLOO computes it from the nodes of the gas file: ATLAS's own where the writer keeps 17 significant
digits, as ORION's does; the tolerance also holds nodes of 16 digits up to coordinates 3e5 cells from the origin); a
piece whose cell of G is not cut, whose facelet of H is not a 105, or whose blocks are not a pair; a retired
cell without its RETIRED record or the reverse; a RETIRED donor that is retired, across an edge or a corner of H, or in
a block that does not cut the retired cell's (G's own cells among them); a RETIRED weight outside [0, 1], or weights
not summing to 1 within 1e-12; a retired cell beside a cell that is neither cut nor retired; a 105 facelet on a block
that cuts none or a 106 facelet on a block none cuts (PAIRS); a 105/106 facelet without a layer-1 donor; a 105 or 106
donor that is not a cell of another block; a 105 donor that is retired, a group's member other than its holder, or in
a block the facelet's block does not cut; a 106 donor across an edge or a corner of H, or in a block that does not cut
the facelet's; layer-1 weights of a 105/106 not summing to 1 within 1e-12; an inlet facelet (401-403, 411, 413) on a
retired cell, or on a cut cell whose face is in FACES (an inlet H covers in part). Of FACES
IGLOO keeps only the faces on the blocks' boundaries, for that last check. The setup line

```
 [IGLOO] cut-overlap: <p> pair(s), <n5> owner facelets (105), <n6> cut-block facelets (106), <c> cut cells (<g> groups), <r> retired cells
```

follows, and this version then stops (`IGLOO: boundary code 105/106 (cut-overlap) is not supported by this version`):
no parcel is tracked on a cut-overlap mesh yet. The coupler's queries `owner_of`, `cut_class` and `group_volume`
(`IGLOO_Mod_Exchange`) answer for each cell of G the cell holding its data, its class and the volume its data refer
to. Verified by `test_cut_reader` and the `refuse-cut-*` cases (see [Contracts](../vv/contracts.md#refusals)).

## Connected faces: the particle search

A face cell is connected when its record names where a particle continues: a 101 (or a 103 with a
partner cell) names the partner cell, a 201 the partner cell across the periodic pair, a 102 its layer-1
donor cells. When a step ends outside its cell through a connected face cell, the cell search tries the
connected cell first — the partner cell, the partner cell after the periodic transport, or each donor by
decreasing weight — together with its ±1 neighbourhood and a walk from the point where the step crossed
the face. Only when that search fails does it fall back to the cell search of the current block and of
every other block, and only when no block contains the point does the face's own rule apply (the 101
index jump, the 201 transport, an exit).

A particle that leaves the domain through a 100 facelet (ATLAS's unresolved connection: a connection or
chimera facelet that found no partner) or through a 102 facelet whose donors and blocks do not hold it is
a *rim exit*; its exit record is an ordinary one (position, `Af` of the facelet, `bc` = 100 or 102). When the bc file holds
any 101, 103, 201, 102 or 100 facelet, `solve` prints once per sweep, summed over the MPI ranks:

```
 [IGLOO] block changes: N via the connected cell, M via the block sweep, K rim exits; stencil refreshed on a block change at a boundary entry: n
```

N counts the particles placed by the connected-cell search, M the block changes the cell search of the
blocks made instead (none on a conformal or overlapping interface whose records are complete), K the rim
exits, and n the gas stencils re-sought under `gas-order = 2` because the cell search at the entry of a
boundary dual cell found the particle in another block.

---

## Connected faces: the gas ghost ring

Under `gas-order = 2` a particle near a connected face samples a dual cell whose outer nodes are ghost
nodes of the face. Those nodes take the connected block's gas, interpolated where they lie.

**Setup.** For every ghost node of a connected face — the nodes of its plane, edges and corners included
(a node shared by two connected faces belongs to the first, in face order; nodes on the symmetry axis are
left to the axis rule) — IGLOO locates the node in the dual mesh of the connected block: around the
partner cell of a 101 (or a 103 with a partner cell), at the node's periodic image around the partner
cell of a 201, around the layer-1 donors of a 102 by decreasing weight, then over the whole dual mesh.
It keeps the dual cell and the weights of its eight nodes (four on a one-layer mesh): trilinear
(bilinear) shape functions at the node, from the cell extents on a cell aligned with the axes and by
Newton iterations to 1e-14 of the cell diagonal otherwise; a node within 1e-12 of the diagonal from a
node of the connected block takes that node's value outright, so the ghost of a conformal interface
between equal cells is the partner centre's value, bit for bit. At a 101 face the ghost nodes of the face
plane sit at the partner centres whatever the cells (see [Block Connections](#block-connections-code-101))
and take their values the same way; the edge and corner nodes, placed from them by the ring's own
cascade, are located where they lie. A node no dual cell holds keeps its own fill. The setup prints

```
 [IGLOO] ghost nodes at connected faces: N interpolated, M not covered
```

and, for a 102 node located in a dual cell none of whose nodes is a listed donor or next to one (the
value is interpolated all the same),

```
 [IGLOO] chimera ghost nodes located away from their ATLAS donors: K
```

**Per sweep.** After every block has filled its own ring (linear fill, wall mirrors, axis, edge and
corner cascade, the mirror ghosts of symmetry planes), each located ghost node takes the weighted sum of the connected block's node values,
for density, velocity, temperature, viscosity, conductivity, γ and R. Every value is computed from the
rings as the blocks' own fills left them before any is written, so no block reads another block's
overridden ring and the result does not depend on the order of the blocks. Edge and corner nodes that
also touch a wall (301) then take the wall's mirror again, and those behind a symmetry plane (300) are mirrored again, from the interpolated values. A face whose ring a parent solver provided
for the sweep keeps it (see [Using IGLOO](using.md#embedding-in-hydra)); on a connected face its edge and
corner nodes are still interpolated unless their other face is provided too.

**Accuracy.** A field linear in space is reproduced at every ghost node, whatever the cells on either
side: the node interpolates the connected block's centres and, near its boundary, that block's own
linear fill, exact on a linear field. On a curved field the ghost is second order, like the fill it
replaces: a node between two centres of the other block is off by at most $q h^2/4$ for a field
$q x^2$ ($h$ the spacing there), against $2 q h^2$ for the block's own linear fill; at an interface
between cells of $h$ and $2h$ whose ghost nodes stay where the block's own fill puts them (a 201, a 103
with a partner cell) the ghost of the fine side reads the coarse block's own fill and is off by
$1.25\,q h^2$. The ghost nodes of a 101 face plane are the partner centres and carry their values,
with no interpolation error.

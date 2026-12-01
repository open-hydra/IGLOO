# Boundary-Condition Records

The layout of `INPUT/bc.txt`, as [ATLAS BCB](https://open-hydra.github.io/ATLAS/user-guide/bcb/) writes it and IGLOO
reads it. What each code does is in [Boundary Conditions](../boundary-conditions.md).

The file has one record per boundary face cell, block by block. Column 6 of the record's header is the code of the
face (`bcdef`). Some codes add a line to the header:

| Codes | After the header |
|---|---|
| `401`, `402`, `403`, `411`, `413` | the [inlet columns](#inlet-columns) |
| `101`, `201` | the [connection line](#connection-line) |
| `102`, `105`, `106` | the [donors](#chimera-donors) |
| `100` and the others | nothing |

## Inlet columns

Per-cell injection properties stored in `bc.txt` columns (after the `bcdef` column) are:

| Column | Quantity |
|--------|---------|
| 1 | $k_\rho/(1-k_{\rho,\mathrm{tot}})$ (401, as ATLAS writes it) or mass flux `gp` [kg/(s·m²)] (402/403) |
| 2 | Particle velocity fraction $k_V = \|v_p\| / \|u_g\|$, $u_g$ the gas velocity of the face (401) or of the injection cell (403); the absolute speed [m/s] (402); the injection length $\delta$ [m] (411/413) |
| 3 | Flow angle α (in-plane inclination from mesh normal) |
| 4 | Flow angle β (out-of-plane) |
| 5 | Initial temperature $T_p$ [K] |
| 6 | Particle radius $r_p$ [m]: the diameter $2r_p$ of a Dirac, the mean of a Normal or LogNormal, the size parameter $x_0$ of a Rosin–Rammler law; unused by a size-distribution file |
| 7 | Width $\sigma_p$: the diameter standard deviation [m] of a Normal or LogNormal, the spread $n$ of a Rosin–Rammler law; $\sigma_p \le 0$ turns a law name into a Dirac; unused by a size-distribution file |
| 8 | Size distribution: a law name — `Dirac`, `Normal`, `LogNormal`, `RosinRammler` (any case) — or the path of a size-distribution file; absent → Dirac |
| 9 | Per-cell injection spacing override `ds` [m] (0 → use global `[IGLOO-BC] ds`) |
| 10 | 401 and 411 only: $G$, the sum of the mass fluxes `gp` [kg/(s·m²)] of the 402/403 records of the cell over every dispersed phase (required) |

The line is split on blanks and tabs (a `normal,` direction token keeps its comma, which is accepted); a
line of 512 characters or more and a token of 256 or more are refused. The laws and their CDFs are
listed under [Diameter Sampling](../../theory/numerics/injection/sampling.md); every law is the
distribution of the injected **mass flow** over the diameter.

## Connection line

Conformal connections (`bcdef` 101) are coincident interfaces between adjacent structured blocks. An extra data line in `bc.txt` gives, for each face cell, its partner cell and the orientation of the partner face: `[block, i, j, k, partner_face, d11, d12, d21, d22]`. On a one-layer (2D) mesh the line carries the same nine integers (`k` = 1, what ATLAS writes) or eight without `k`; IGLOO tells the two apart by the count, and any other count stops the run (`IGLOO: a 101/201 connection line is not 9 integers (8 on a one-layer mesh)`). The same line, and the same reading, belong to a periodic (201) face.

## Chimera donors

A chimera face lies inside another block: the two blocks overlap. ATLAS writes, after the facelet's
header, a counts line — the donor counts `n1 n2` of the two ghost layers behind the facelet — and then
`n1 + n2` donor lines, one per donor cell of another block: `block i j k weight` (the weights of each
layer are volume fractions normalised to 1; layer 1 first). With several families the payload is
repeated in every copy of the face table.

What IGLOO keeps and checks of them: [Chimera faces](connected-faces.md#chimera-faces-102).

## Several families

A family is one population of one material: the `<groups>` of every material line of `phase.txt`, summed, numbered material by material (`famID` = 1, 2, … in phase-file order, populations inside each material). ATLAS writes `<name>-bc.txt` in the same order — for every mesh block, one copy of the block's complete face table per (material, population) — so IGLOO accepts two layouts and tells them apart by the record count:

| Records in the file | Read as |
|---|---|
| one per boundary face cell of every block | one copy: its inlet line feeds **every** family (what ATLAS writes for a single-population phase) |
| the family count × that | one copy per family: copy `c` of each block is family `c` |
| anything else | refused at setup: `IGLOO: bc.txt record count is neither one copy nor one copy per family` (the three counts are printed first) |

With one copy per family, copy 1 tags the face cells, and every later copy must repeat copy 1's header integers and codes record by record — otherwise the run stops with `IGLOO: bc.txt family copies do not repeat the faces of copy 1`.

The inlet columns (loading, velocity, direction, temperature, radius, width, law, `ds`, $G$) are then per family. The 401 normalisation over the families is ATLAS's: column 1 carries $k_{\rho,\mathrm{fam}}/(1-k_{\rho,\mathrm{tot}})$, $k_{\rho,\mathrm{tot}}$ summed over every family of every dispersed phase of the cell, and column 10 the fixed mass flux $G$ of the cell, so that $\dot m_p = \mathrm{col}_1\,(\dot m_\mathrm{gas} + G A_\mathrm{cell})$; IGLOO takes both as written, so a one-copy file fed to $F$ families of loading $k_\rho$ holds $k_\rho/(1-F k_\rho)$ (as `tests/tools/bc401.py` writes the fixtures).

ATLAS stops on a sum of 1 or more, and IGLOO stops after reading the file on a column 1 or $G$ that is negative or not finite (`IGLOO: bc.txt 401 inlet: krho/(1 - krho_tot) and G must be finite and >= 0`, the cell and the smallest values printed first) and on a 401 line without column 10, written by an ATLAS before the rule (`IGLOO: bc.txt 401 line without G (an ATLAS before the mixture rule): regenerate it`).

For 101/201 cells the connection line is read from every copy and the last one is kept (ATLAS writes the same line in each); for a chimera (102) facelet copy 1's payload is kept and every later copy must repeat its donor counts.

Verified by `test_bc_families` (one and two blocks) and the `two-fam-bc`, `refuse-bc-copies`, `refuse-bc-copy-order`, `refuse-bc-no-g` and `refuse-krho-negative` cases (see [Injection](../../vv/injection.md#two-fam-bc) and [Contracts](../../vv/contracts.md#refusals)).

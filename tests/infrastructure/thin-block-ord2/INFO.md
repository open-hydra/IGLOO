# thin-block-ord2

At gas order 2 the ghost ring of a block is filled by linear extrapolation, ghost = 2 c(1) − c(2), with c(1) the
cell at the face and c(2) the next one inward (`fillGhostGradient`, `src/lib/obj_block.f90`); the edge and corner
ghosts cascade from the face ghosts the same way, and so do the ghost node positions (`fill_dual_nodes`,
`src/lib/allocation.f90`). In a block one cell thick along a direction, c(2) along it is the ghost across the block.
The fill takes the block's one cell there instead (2 c − c = c, exact: no gradient across one cell), the edge and
corner ghosts of a block one cell thick along y take the face ghost beside them, and their nodes the parallelogram of
the two face ghost nodes beside the corner and the cell's centre. A block one cell thick along z is planar: any block
with one cell along k makes the mesh 2D (`allocation.f90`, `mesh2D`).

Decks: `tools/make_box_case.py` with standard/drag-stokes's `input.ini` at `gas-order = 2`, side faces 400:

| deck | options | thin along |
| :--- | :--- | :--- |
| x3 | `--nx 2 --blocks 2` | x (two blocks joined by a 101 face), 3D |
| y3 | `--ny 1` | y, 3D |
| x2 | `--nx 2 --blocks 2 --nz 1` | x, planar |
| y2 | `--ny 1 --nz 1` | y, planar |

each with a uniform gas and with T linear in x (`--gradient 1000`).

`check.py <IGLOO> <blocksweep>`:

- R: `blocksweep --gas INPUT/solfile.tec --partner-check --ring-all` at 1 rank; every ring entry (in a planar block,
  those at k = 1, the only layer it has) against its known value: every gas field bit for bit equal to its column's
  value (outside the block: the partner's adjacent cell through the 101 face, else 2 g(1) − g(2), or g(1) for one
  cell), so the uniform gas gives the cell's value everywhere; every node on the lattice of the cell centres within
  2e-15 m (16-digit node coordinates and the reflections' rounding: at most 1.3e-15 m).
- T1, T2: `IGLOO` on x3 twice at 1 thread, the heap filled with 165 and with 85 (`MALLOC_PERTURB_`): both exit 0
  with the source field and exit rows, every file of `OUTPUT/` byte for byte equal.

RED: the face fill reading c(2) of a block one cell thick along x: T2, four of the five files differ between the two
fills, and R on x3 and x2; the edge, corner and node cascade without the one-cell rule along y: R on y3 and y2.

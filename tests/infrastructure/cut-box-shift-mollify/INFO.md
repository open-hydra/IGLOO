# cut-box-shift-mollify — the smoothing stops at the cut

**The case.** `cut-box-shift` (`refusals/cut-shift`'s `INPUT/`, linked: H = x in [20.3 dx, 30.3 dx] cuts
drag-stokes's box, G's cell 21 open 0.3 merged with cell 20, 22-30 retired, 31 open 0.7) with the field mollifier at its
default (8 passes), `out-file = ALL`. Every face of a retired cell is closed and H has no link to G, so each part is
smoothed alone, on the cells' own volumes, each group carried by both members during the passes and gathered on its
holder after them.

**Sibling.** `ref-nomollify/`: this `input.ini` with `mollify = off`, run by `check.py`.

| id | kind | assertion |
|---|---|---|
| M1 | target | the deposited composite of the log: final = raw to 1.1e-13 of each component's \|raw\| (a deposit's round-off 1.1e-15 times 100, the bound of `test_mollify_blocks`'s smoothing legs) |
| M2 | target | Fx summed over H's cells equal to `ref-nomollify`'s to 1.1e-13 relative (H is smoothed alone) |
| M3 | target | G's retired cells 0 in every field; the group's other member 0 in `source.tec` and its holder's values in `euler1.tec` |
| K1 | target | the crossings line: 25 entries, 25 exits, 0 retired or handed, 0 lost |

**GREEN** (ifx 2023.1.0, one thread): M1 3.0e-15, M2 0. The same case runs at 1, 2 and 5 threads
(`threads-cut-box-shift-mollify`), twice in one process (`repeat-cut-shift`) and, in an MPI build, at 1 and 4 ranks
(`mpi-consistency-cut`).

**RED.** The smoothing's closed-face mask off: M1 1.3e-3 of \|raw\| (the composite leaks into the retired cells),
M3 1350 cell values off; M2 still holds (H is not linked to G). The owner rule off: K1 (0, 0, 0, 0).

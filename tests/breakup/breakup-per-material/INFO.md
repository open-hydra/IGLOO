# breakup-per-material — the breakup model and its constants per material

`tab-e2e`'s box (its `solfile.tec` symlinked) with four water materials on a hand-written `INPUT/phase.txt` and a
four-zone `INPUT/properties.dat` (`tab-e2e`'s water zone four times, one per material). `[IGLOO-Physics]` has
`breakup = TAB Reitz-KHRT none Reitz-KHRT`:

| material | phase-file line | runs |
|---|---|---|
| A | `A 1 Comega=10` | TAB with `Comega` 10 |
| B | `B 1 B1=40` | KH-RT with `B1` 40 |
| C | `C 1` | no breakup: its `sigma` and `mu-liq` are `-` |
| D | `D 1 B1=30` | KH-RT with `B1` 30 |

`[IGLOO-Phase]` gives `sigma` and `mu-liq` per material. `INPUT/bc.txt` is
`tab-e2e`'s with `krho` 0.085 instead of 0.34: one boundary table feeds every family, and a parcel's mass flow divides
by one minus the sum of the families' `krho`, so the four together carry `tab-e2e`'s 0.34.

## What it verifies
`check.py` reruns the case once per material X as a sibling `ref-X`: the same four materials, box, boundary table and
properties, a phase file without constants, X's model as the one word of `[IGLOO-Physics]` and X's constant for every
material in `[IGLOO-Breakup]` (`ref-A`: `TAB`, `Comega = 10`; `ref-B`: `Reitz-KHRT`, `B1 = 40`; `ref-C`: no breakup,
no `sigma` or `mu-liq`; `ref-D`: `Reitz-KHRT`, `B1 = 30`). Per material:

- `trajectories-X.dat` and `outloc-X.dat` equal `ref-X`'s as sorted multisets of lines;
- the children lines of B's and D's group blocks in `run_out.txt` (`number of children`, `max … sheds from one
  parcel`) equal the siblings';
- every row of `trajectories-C.dat` keeps its parcel's injected diameter.

Two checks read the case alone, since a constant lost in both runs would agree with itself: the setup log line of A, B
and D (`>> [material <i>] breakup=<model> constants: ...`) lists its line's constant (`Comega=1.000E+01`,
`B1=4.000E+01`, `B1=3.000E+01`), and B's children lines differ from D's.

## Pass criterion
Exact equality. The two runs differ only in where X's model and constants come from (the line's word or
`[IGLOO-Physics]`, the material's own row or a row under `-`): the families, the inlet's mass-flow split over them and
the random streams (seeded by the family and the parcel ID) are the same; KH-RT and C draw nothing; a constant is the
same list-directed read of the same string in both files.

## Falsification
- Every group given material 1's breakup fields: B, C and D break as TAB.
- A constant looked up by its key alone, whatever the model: not seen here (A's `Comega` is TAB's, the first
  match); `test_material_constants` MC6 fails on `ETAB`'s `Comega`.
- The defaults laid over the constants (`read_breakup_constants` after `apply_constants` in `IO.f90`): the log checks
  of A, B and D fail.
- The word of a material taken from another place of the list: the sibling equality fails.

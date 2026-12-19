# ord2-births

At gas order 2 a parcel's geometry cell is not followed while it moves through interior gas dual cells, so the cell
its record carries at a birth (a breakup child, a burnout residue) can lie far behind its position. The newborn's gas
dual cell is searched among the neighbours of its parent's dual cell at that point, which the integration tracks at
every crossing; the face rule then chooses among the cells that hold the point. A search seeded at the stale
geometry cell finds no dual cell holding the point and takes the nearest candidate, which the solver counts and
reports (`[WARNING] <n> gas dual-cell search(es) that no dual cell of the block accepted: the nearest candidate
taken`).

Legs:
- R: this directory's run, `burn-box-residue`'s deck (its `INPUT/` linked) at gas order 2: 25 aluminium parcels burn
  out about 30 cells past their injection cell, each leaving a parcel of the carried oxide.
- K: `OUTPUT/leg-k`, `input-k.ini` on `make_box_case.py --no-inlet --ug 200 --u2 300` (60 x 5 x 5 cells, gas 200
  m/s, 300 m/s in the cells beyond x = 0.075 m) with `khrt-e2e`'s water tables: five 0.6 mm drops start at x =
  0.0016 m at the gas speed, off the dual faces in y and z, and shed Reitz-KHRT children only past the speed step.

Checks, per leg: the run ends (exit 0); births exist (K: every child born more than two cells past the injection,
the premise); no search that no dual cell accepted. A search that a dual cell accepts gives the cell of the face
rule (`ruleDualCell`), so the count is the witness of the cell.

RED with the search seeded at the parent's last geometry cell: R 16 searches no dual cell accepted (25 residues), K 5
(5 children, born at x = 0.0833 m).

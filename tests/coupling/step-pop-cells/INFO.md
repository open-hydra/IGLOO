# step-pop-cells

A binary population file of another mesh is refused when read: every parcel in flight must name a cell of this mesh
and lie inside it (`readBinary`). Deck A (`../step-deck-a`), the three parcels of `pop.txt`; `stepdrive pop` writes
`OUTPUT/a.bin`, and two copies change the first parcel's slot (offsets from `tools/step_tools.decode_pop`): its cell's
i set to 63 (the block has 60), or its x moved by one cell. `stepdrive run 1 1e-4 1 … a.bin` runs; the two copies exit
1 on `IGLOO: the population file …: parcel 1 of A names cell (1,63,3,3), outside its block (a file of another mesh?)`
and `… lies outside the cell it names, (1,10,3,3) …`.

RED: the reader without the check: both copies are read and run (exit 0); the out-of-range cell's gas is read past
its block's arrays (the first offer 1.5048e-4 instead of 1.4496e-4).

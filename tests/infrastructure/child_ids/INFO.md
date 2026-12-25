# INFO — child_ids (the breakup children's ID rule)

The o-th child (o = 1 … 1000) of a parent P of generation g, in a group of n0 pinned parcels, takes the ID
`childID(n0, P, o) = B(g+1) + (P − B(g) − 1)·1000 + o`, with B(0) = 0 and B(g+1) = B(g) + n0·1000^g: each generation
has its band, and the ID follows from the parent's ID and the ordinal alone. `childGen` gives an ID's generation and
`childGenCap` the deepest generation whose IDs stay within int64: 4 up to n0 = 9 214 148 (`IGLOO_data_phases`; the
closed form is `tests/tools/child_ids.py`).

## Tests (`test_child_ids.f90`, ctest `test_child_ids`, labels `unit;infrastructure;breakup`)

- `childID` at the band starts of n0 = 25 (26, 1026, 25025, 25026, 25025025, 25025026), of n0 = 1 (2) and of
  n0 = 8998 (9 006 998);
- −1 for a group without pinned parcels (n0 = 0, −2), never an ID;
- `childGen` at the band edges of n0 = 25;
- `childGenCap` 4 up to n0 = 9 214 148 and 3 from 9 214 149 to `huge(1)`;
- the last generation-4 ID of n0 = 9 214 148, 9 223 371 371 371 362 148, within int64.

## Falsification

`childID` returning 0 for n0 < 1: the check of a group without pinned parcels fails.

# exchange-birth-ids

The ID columns of a steady sweep's text particle files are chosen per material when its files open: 20 characters
(the plane file's ID and parent 2 × 20) when the material sheds breakup children or the largest ID its sweep can write
is above 9 999 999, else 8 (the plane file's 10). The largest ID is a set-up count, the same on every rank: a group's
pinned parcels are IDs 1 to their count, a 0-group line's residues and births IDs 1 to birthBase + its births.

`test_exchange birth-ids <base>` on zero-group-line's deck (A injected, B a 0-group line) with `plane-x = 0.03 0.08`
and `time-end = 2e-3` s sets B's birthBase to base, as many burnout residues before its births would, and adds two
births of B (cells (10, 3, 3) and (30, 2, 4) at 5 m/s): IDs base + 1 and base + 2. Each crosses a plane and is inside
at time-end. One sweep at one thread (`check.py <test_exchange> [<mpiexec> <flag>]`).

| Leg | Expected |
|---|---|
| N | base 9 999 997 (largest ID 9 999 999): B's trajectory, scatter, exit, plane and snapshot files at 8 characters (the plane's 10) |
| W | base 9 999 998 (largest ID 10 000 000): at 20 (the plane's 2 × 20) |
| H | base 99 999 998 (largest ID 100 000 000): at 20 |
| each | every row of B's five files splits on blanks into its header's columns, is as long as its layout and holds its ID (the plane's ID and parent 0) right-justified in its column; each file holds both IDs; A's files (a few pinned parcels) at 8 characters |
| M | `mpi-birth-ids`: W and H at 2 ranks (birth 1 drained on rank 0, birth 2 on rank 1; the rank witness `MPI ranks = 2`): every merged file of B the 1-rank file byte for byte |

RED on the build before this case (the ID columns at 8 characters whatever the largest ID), 10 failures, N passing:
W's trajectory file 8 of its 16 rows split on blanks into one field too few (the ID 10 000 000 printed against the
field before it), its scatter file 9 of 12, its exit and snapshot files 1 of 2, every row of the five at the narrow
length; H every row of the four (100 000 000 in asterisks: 8, 9, 1 and 1 rows). The plane file's 10-character
columns hold both IDs with a blank before them: its rows fail on their length only.

Plants: the narrow columns' limit one higher (the rule wide above 10 000 000): leg W fails on its five files, and
`test_id_rows` on its own check (wide at the largest ID 10 000 000). The largest ID taken from the births this rank
drains: `mpi-birth-ids` fails on leg W (rank 0 drains ID 9 999 999, rank 1 ID 10 000 000), each of its five merged
files differing from the 1-rank file; leg H passes, both ranks' IDs above the limit.

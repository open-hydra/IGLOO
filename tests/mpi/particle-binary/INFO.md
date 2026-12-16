# INFO — mpi/particle-binary (binary particle files over the rank count, **GREEN**)

mpi/consistency's deck with `[IGLOO-IO] particle-format = binary`, run at 1 and 4 ranks by `check.py` (it launches
`mpiexec` itself, as mpi-consistency does). Each rank writes its shard `<kind>-<mat>.rank<r>.bin`, indexed by parcel
block; the root merges the shards by (group, parcel ID), the merge of the text files, and deletes them. Gates: the
rank witness, no shard left, every `.bin` the 1-rank file byte for byte.

RED: `ext = '.dat'` in `merge_rank_particle_files`: the merge stops on `rank-file merge: cannot open shard` (M0) and
the `.rank<r>.bin` shards stay (M1).

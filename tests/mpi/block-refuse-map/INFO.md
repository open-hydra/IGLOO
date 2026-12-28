# block-refuse-map (`mpi-block-refuse-map`)

An owner map gives one rank of the run to every block of the mesh, the same map on every rank, before
`setup_static` (`set_block_owner`, `src/lib/obj_IGLOO.f90`; `check_block_owner`, `src/lib/IGLOO_Mod_MPI.f90`).
Deck: a 2-block box (`tools/make_box_case.py --blocks 2`, `standard/drag-stokes`'s `input.ini`), `blocksweep` at
2 ranks × 1 thread, five runs:

| leg | arguments | refused with |
|---|---|---|
| M1 | `--owner 0 --setup-only` | `1 owners for a mesh of 2 blocks` |
| M2 | `--owner 0,2 --setup-only` | `an owner is not a rank of this run` |
| M3 | `--owner 0,1 --owner-rank 1 1,0 --setup-only` | `the ranks were given different owner maps`; no rank ends its set-up |
| M4 | `--owner 0,1 --late-owner` | `set_block_owner: after setup_static`; no rank returns from the call |
| M5 | `--owner 0,1 --no-owner-rank 1 --setup-only` | `some ranks were given an owner map, others none`; no rank ends its set-up |

Each input passes the other refusals (M1's owner is a rank; M2's map has the mesh's length; M3's two maps are each
valid), so each message is reached by its own input. M3 is the collective check: rank 1 alone holds another map
(`--owner-rank`), and every rank must stop. M5: rank 1 calls no `set_block_owner` (`--no-owner-rank`); the ranks
reduce whether they hold a map before any check that only the ranks with a map would enter, so every rank stops.
`check.py` requires the rank witness, a non-zero exit and each leg's message, each run within 120 s.

RED: each message changed in turn (M1, M2, M3); the check after `setup_static` removed: M4, the call returns on
both ranks; the reduction of M5 removed: rank 0 waits in the map's broadcast that rank 1 never enters, the run does
not end within 120 s (the time limit is the witness).

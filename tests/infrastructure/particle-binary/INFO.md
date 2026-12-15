# INFO — infrastructure/particle-binary (the binary particle rows word for word, **GREEN**)

`test_particle_bin.f90` writes through `IGLOO_records` with `particle-format = binary`, the production writer:
`ps_head`, `rec_push`, `rec_emit` and the ordered window, the second parcel's block handed first.
- `ka-outloc.bin`: three outloc rows with time (`L_EXIT_T`): −0.0, the smallest subnormal (built by `transfer`),
  `huge`, `tiny`, 1/3, −1/7, an ID of 9 digits, codes 401 and 301. The 39 row words (group, then the 12 fields) must
  be the pushed values' 64 bits, the integer fields as int64; `ka-expected.txt` lists them in hex as two 32-bit halves
  (no decimal read on either side).
- `ka-traj.bin`: one trajectory block of three rows (`L_ROW`, 104 bytes a row) with a 201 wrap to image 3 before the
  third (`rec_break`, `rec_emit_traj`): group, parent and image lead each row.

`check_ka.py` then reads `ka-outloc.bin` through `scripts/igloo_particles.py`: the header's kind, material, groups,
column names, types and descriptors, and the 39 words exactly.

## RED
- Reals stored as float32: 42 words differ.
- The integer fields written as reals: outloc columns 10 and 12, the trajectory ID.
- The image not advanced at the wrap: `trajectory row 3 column 3`.
- Two columns exchanged: the words of both columns.

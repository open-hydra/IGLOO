# steady-rank-residue

Steady block mode with burnout residues continued across a rank face.

Deck: `combustion/burn-box-residue` (25 aluminium parcels in a uniform 10 m/s box; at burnout, x = 72.247 mm, each
leaves a residue of its alumina cap, born undercooled: it freezes, then relaxes) on `tools/make_box_case.py --blocks 2
--kv 1.0 --kt 1.0 --rp 15e-6`, the rank face placed by `--stretch R` (the 4-block twin unstretched: faces at 37.5, 75
and 112.5 mm); 5 sweeps, K = 1, K = 3 on the twin.

The residue's model reads its diameter, mass and heat capacity from the auxiliary array integrate packs at the
parcel's first entry; the parcel's own diameter is recomputed after every segment and can differ from that value in
the last bit. The rank that continues a residue takes the stopping rank's array.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| conv, K, witness | as `steady-rank-101` (`tests/mpi/steady-rank-101/INFO.md`), at R = 1.0 | the 1-rank sweep | as there |
| B | R = 1.0: the legs again with `particle-format = binary`; from sweep K + 1 on every binary particle file | the 1-rank file | byte for byte |
| F | the face after the burnout point, R = 1.02, 1.04, 1.06 (74.3, 73.5, 72.8 mm): the 2-block legs in text and binary, from sweep 2 on | the 1-rank sweep | as conv; binary byte for byte |
| P | the face before it, R = 1.08, 1.1 (72.1, 71.4 mm): the parents cross it and burn out on rank 1; the same legs | the 1-rank sweep | as F |

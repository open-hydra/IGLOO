# steady-rank-limits

The two limits of the record word in block mode: a material with more than 1023 groups, and a parcel that crosses
more than 1023 rank faces. Both stop every rank with their message.

`groups` (`mpi-steady-rank-limits-groups`): `tools/make_box_case.py --blocks 2` with 1023 inlet families (each inlet
record's loading 1e-6), then 1024.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| G1 | 1023 groups at 1 rank: the exit file's zone titles name groups 1 to 1023, each once, no `***` | — | exact |
| G2 | 1023 groups at 2 ranks: sweep 2 | the 1-rank sweep | byte for byte |
| G3 | 1024 groups at 2 ranks: 'IGLOO: block mode: a material with more than 1023 groups', no sweep-1 exit file | — | refused |

`faces` (`mpi-steady-rank-limits-faces`): the periodic two-block box (`--blocks 2 --nx 4 --ny 1 --nz 1 --no-inlet
--periodic-x`, map 0,1), one parcel, `time-end = 2.488e-3` s, 5 sweeps. The hand-over count of the arrivals is preset
by the driver (`blocksweep --seg-start P`: after sweep 1 every arrival's count set to P - 1); the walk to 1023 real
crossings is not run.

| id | gate | oracle | tolerance |
| :--- | :--- | :--- | :--- |
| C1 | 1 rank, 5 sweeps | — | runs |
| C2 | 2 ranks, `--seg-start 1021`: the arrival reaches 1023; sweeps 4 and 5 | C1's exit and snapshot files | byte for byte |
| C3 | 2 ranks, `--seg-start 1022`: the 1024th crossing refused, 'IGLOO: block mode: a parcel crossed more than 1023 rank faces'; sweep 3's exit file written, sweep 4's not | — | refused |

Measured: G1 1023 titles, groups 1 to 1023, 0 `***`; G2 sweep 2: 0 of 4 files differ; G3 exit 1, the refusal on 1
rank, no sweep-1 exit file; C2 sweeps 4 and 5 equal C1's, 12 hand-overs; C3 the refusal once, exit 1.

RED: the group refusal removed: 1024 groups at 2 ranks run and sweep 2's files differ from one rank (group 1024
decodes as group 0); the crossing refusal's message changed: C3 finds it 0 times.

# INFO — repeatability/out-sweep-stop (the size stop in a sweep without files, **GREEN**)

## What it runs
One parcel of material A, injected at the box centre with v = 5 m/s along y and no drag, circles the periodic box
(faces 3/4 periodic, the rest walls) until `time-end` = 0.4 s. `fsample-traj = 1000000` makes its scatter cloud
about 3e7 markers per second of flight, so its scatter rows pass 1 GiB at about 0.27 s; the parcel ends at
`time-end` and the run stops with ` IGLOO: parcel 1 made more than 1 GiB of scatter records in one sweep`.
`tests/support/outsweep.f90 first` runs it with sweep 0 not written (`set_output(.false., '')`), and `outsweep all`
in `ref-all/` with every sweep written. One thread. About 3 s and 0.75 GB resident (the written run holds the rows).

## What `tools/check_outsweep_stop.py` gates
- G1 both runs stop with the same non-zero exit code on the size stop, the same parcel and stream.
- G2 both stop in sweep 0 (the last sweep banner is sweep 0's, `OUTPUT/mem-0.bin` is never written); the run
  without files printed sweep 0's notice and left no particle file.

## RED
rec_push and rec_emit returning at once in a sweep without files (the code before the fix): the parcel runs to
`time-end` without a stop, sweep 1 (written) stops on it.

```
  non-writing run: exit 1, stop ('1', 'scatter'), last sweep 1, mem-0.bin written
  reference run: exit 1, stop ('1', 'scatter'), last sweep 0, mem-0.bin absent
[FAIL] G2 the non-writing run did not stop in sweep 0 (last sweep 1)
```

## Deck
`tools/make_box_case.py INPUT --periodic-y --no-inlet --ug 0 --nx 6 --ny 4 --nz 2`; `phase.txt` and
`properties.dat` linked from `tests/common`.

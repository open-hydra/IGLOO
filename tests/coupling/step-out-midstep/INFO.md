# step-out-midstep

A `writeout` inside a time-accurate step (after `Shared_Step_Stage`, before `Shared_Step_End`) stops with `IGLOO:
writeout: inside a time-accurate step (Shared_Step_End first)` (`stepdrive midout`), judged by
`tools/check_refusal.py` in `OUTPUT/midout/`; nothing is written. Deck A through `../step-sequence` (its `input.ini`,
`INPUT` and `pop.txt`).

RED: a `writeout` that writes `source.tec` inside a step and returns (`RETURNED writeout` in the step log).

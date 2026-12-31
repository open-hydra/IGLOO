# step-out-midstep

A `writeout` inside a time-accurate step (after `Shared_Step_Stage`, before `Shared_Step_End`) stops with `IGLOO:
writeout: inside a time-accurate step (Shared_Step_End first)` (`stepdrive midout`), and a `write_population` there
with `IGLOO: write_population: inside a time-accurate step (Shared_Step_End first)` (`stepdrive midpop`; also
before the step's first stage, `midpop0`): a
population file describes the state between steps, which its records' lengths need. Each leg is judged by
`tools/check_refusal.py` in `OUTPUT/<mode>/`; nothing is written. Deck A through
`../step-sequence` (its `input.ini`, `INPUT` and `pop.txt`).

RED: a `writeout` that writes `source.tec` inside a step and returns (`RETURNED writeout` in the step log); a
`write_population` that writes `OUTPUT/midpop.bin` inside a step and returns.

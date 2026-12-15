# step-stages

The offer and the step share their stage count: `next_step(3)` offers the step of a 3-stage gas solver (r1 0.39),
`give_step` takes it, and `Shared_Step_Begin(1)` stops with `IGLOO: Shared_Step_Begin: the step was offered for 3
stages (next_step), begun with 1` (`stepdrive stages`), judged by `tools/check_refusal.py` in `OUTPUT/`. Deck A
(`../step-deck-a`), frozen gas at rest.

RED: `Shared_Step_Begin` without the check: the step begins, about 9 times the 1-stage bound (r1 0.045).

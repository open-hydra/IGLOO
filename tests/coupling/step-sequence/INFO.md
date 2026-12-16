# step-sequence

The call sequence of a step: after a completed step of one stage, `Shared_Step_Stage`, `Shared_Step_Events` and
`Shared_Step_End` called alone (no `Shared_Step_Begin`) each stop with `IGLOO: Shared_Step_<call>: no step has begun
(Shared_Step_Begin first)` (`stepdrive seq stage|events|end`), judged by `tools/check_refusal.py` in
`OUTPUT/<call>/`. Deck A (`../step-deck-a`), frozen gas at rest.

RED: `Shared_Step_End` that keeps the step's stage count: `Shared_Step_Stage(1)` runs on the previous step's start
state and step (it returns); `Shared_Step_Events` and `Shared_Step_End` stop with the out-of-order messages instead.

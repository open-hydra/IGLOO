# ta-refuse-inside

What time-accurate block mode refuses inside a step, at 2 ranks × 1 thread under the map 0,1 on `tools/ta_rank.py`'s
101 deck (`stepdrive refuse-inside`).

| id | run | wanted |
| :--- | :--- | :--- |
| R-next | a 2-stage step begun, its first stage taken, then `next_step` | `IGLOO: block mode: next_step inside a step`; the step began, the call did not return |
| R-tau | the same, then `relaxation_time` | `IGLOO: block mode: relaxation_time inside a step`; the step began, the call did not return |

Each run: the rank witness, a non-zero exit, the message.

RED: either refusal removed: the call returns (a `RETURNED` line) and the run goes on.

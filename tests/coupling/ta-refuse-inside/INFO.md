# ta-refuse-inside

What time-accurate block mode refuses inside a step, at 2 ranks × 1 thread under the map 0,1 on `tools/ta_rank.py`'s
101 deck (`stepdrive refuse-inside`).

| id | run | wanted |
| :--- | :--- | :--- |
| R-next | a 2-stage step begun, its first stage taken, then `next_step` | `IGLOO: block mode: next_step inside a step`; the step began, the call did not return |
| R-tau | the same, then `relaxation_time` | `IGLOO: block mode: relaxation_time inside a step`; the step began, the call did not return |
| R-zero | the gas-order-2 deck without the partner layers (`--no-partner`), one step | `was never handed (set_partner_face)` |

Each run: the rank witness, a non-zero exit, the message.

RED: either refusal removed: the call returns (a `RETURNED` line) and the run goes on; the partner check removed: the
step runs on the zeroed partner gas.

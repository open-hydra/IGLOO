# step-out-tag

The outputs of a time-accurate run (`writeout`) under `set_output`: the tag of the last call names every file of the
output (`''` before any call, the parent's tag after one), `set_output(.false., …)` writes nothing. The driver plays a
coupler (`stepdrive out`): 10 steps of `1e-4` s with 3 stages on deck R (`../step-restart`: its `input.ini`, `INPUT`
and `pop.txt`), an output after every 5th step and the run's last write, at one thread.

| leg | rule | files |
| :--- | :--- | :--- |
| G1 | `number` (`[MOSE-IO] sol-overwrite = false`) | `-1`, then untagged (the run's last write) |
| G2 | `keep` (`sol-overwrite = true`) | untagged only, the bytes of G1's |
| G3 | no `set_output` call | untagged only, the bytes of G1's |
| G4 | `set_output(.false., tag)` | none; one notice a write |
| G5 | `number`, a write due at the last step, then the last write | `-1`, `-2`, untagged; `-2` and untagged the same bytes |
| G6 | no call, `reset_state` before each step | untagged only, the bytes of G1's |

RED: a `writeout` that writes the source untagged whatever `set_output` said (G1 and G5 miss their numbered files, G4
finds one); a file written after `set_output(.false.)` (G4); the steady `fileTag()` in place of the time-accurate rule
(G6: `source-sweep10.tec`).

Not seen here: what the files hold (the other `step-*` cases); the tag hydra passes (hydra's gates).

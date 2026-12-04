# Runtime Changes

IGLOO reads four keys again from `input.ini` at the start of every sweep. A coupled run can therefore change them
between sweeps; a run of IGLOO alone has one sweep.

| Key | Section | A missing or invalid value |
|---|---|---|
| `time-end` | `[IGLOO-Parameters]` | keeps the value in force. It is read again only when it was set at the start |
| `max-reflections` | `[IGLOO-Numerics]` | keeps the value in force (below 1 is invalid) |
| `graze-standoff` | `[IGLOO-Numerics]` | keeps the value in force; 0 or less is also reported |
| `corner-clear` | `[IGLOO-Numerics]` | keeps the value in force (only `on` and `off` are valid) |

The log prints the values of each sweep. Every other key is read once, at setup.

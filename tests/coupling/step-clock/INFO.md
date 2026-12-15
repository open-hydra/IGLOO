# step-clock

The run's clock. Deck E1 (`../step-events-e1`: two blocks joined by 101, 201 on the y faces) and step-events-e1's three
ballistic parcels (one leaves through x = 0.15 at step 6), 2 stages, dt = 1e-4, one thread, `set_time` at t0 = 0.37 s
through `stepdrive run ... - 0.37`:

- A, 10 steps: `run_time` after each step = t0 + s dt; every live parcel's time equals it bit for bit; parcel 3's exit
  record holds the time of step 6 (0.3706); the written file's time is `run_time`.
- B, 5 + 5 steps through a binary file, the second run without `set_time` (the clock is the file's): the file and the
  exit records equal A's byte for byte. C: the same with `set_time` at the file's time as printed (taken).
- D, the binary file named by `[IGLOO-Parameters] population`: the clock starts at its time; 5 steps equal A's file.
- The stops: `set_time(-1)`, `set_time` after a step, `set_time` off a binary file's time, a binary file read after
  `set_time` off its time (`read_population`), `write_population` at a time other than the clock.

RED: `set_time` not giving the text parcels the time: their times stay n dt (A, B, D fail). The clock not advanced in
`Shared_Step_End`: `run_time` stays 0.37 (A, B, D fail). The population key ignoring the file's time: D's clock starts
at 0 and its file differs from A's.

# step-inj-threads

A guard: the release record (`injection-A.bin`), the exit record (`outloc-A.bin`) and the population file of a run
with injection are the same bytes at 1 and 4 threads. Deck J of step-inj-train, N = 3, dt = 1e-4, 400 steps, with the
Dirac law and with the Rosin-Rammler law (each parcel's diameter the first draw of its own stream); the one-thread
run must hold 156 releases and 100 exits (a comparison of empty files would pass on a build that releases nothing),
and the Rosin-Rammler run at
least 150 distinct diameters.

It is GREEN by construction (the releases are committed serially, in site order, in `Shared_Step_Begin`, each
diameter from the stream of the parcel's family and ID); it turns RED under a change that builds or commits the
releases in a parallel loop (IDs or slot order by thread) or draws the diameters from a shared stream. The grid
fields are not compared (their `!$OMP ATOMIC` sums re-associate across thread counts).

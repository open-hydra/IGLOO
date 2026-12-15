# step-pop-binary

A binary population file named by `[IGLOO-Parameters] population` starts a new run from its parcels: its exit records
are replaced at the first step, as with a text file; only `read_population` (a parent continuing a run) appends to
them. Deck A (`../step-deck-a`), the three parcels of `pop.txt`; `stepdrive pop` writes them as `OUTPUT/a.bin`. Two
runs of `stepdrive run 1 1e-4 2`, each in its own directory under `OUTPUT/` with this `input.ini` but for the key:

- `text`: `population = ../../pop.txt`;
- `new`: `population = ../a.bin`, its `OUTPUT/outloc-A.dat` seeded with a sentinel line first.

Checks: N1 the binary run prints ` [IGLOO] time-accurate: population read from ../a.bin (binary): a new run from its
parcels at its time, its exit records replaced (read_population continues a run)`; N2 its `outloc-A.dat` starts with the header
and holds no sentinel; N3 its final population file equals the text run's byte for byte; Z `a.bin` with its first
parcel's diameter, or its mass, set to 0, named by the key: the read stops (`has an N, M, m or d that is not positive
and finite`), as the text reader refuses d <= 0.

RED: the tip before the notice fails N1; with `taContinued` set after `loadPopulation` (a run from the key treated as
continued) N2 fails too; without the check of the binary reader the d = 0 run goes on with a parcel out of the
step bound and the m = 0 run stops later, in the offer.

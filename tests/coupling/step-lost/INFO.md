# step-lost

A parcel whose end-of-step position no cell holds ends with bc 0 in the exit records, and the step's events report
the count once, as the steady sweep reports its own: ` [WARNING] step 1: 1 parcel(s) whose end position no cell
holds: ended, bc 0 in the exit records`. Deck A (`../step-deck-a`), the three parcels of `pop.txt`; `stepdrive lost`
takes two 1-stage steps at the offer and marks the first parcel lost before the first step's events (no fixture loses
a parcel by itself). Checks: the one warning, of step 1 only; the exit records hold parcel 1 with bc 0 and nothing
else; two parcels live after each step.

RED: the events without the count: no warning (the parcel still ends with bc 0).

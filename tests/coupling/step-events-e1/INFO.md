# step-events-e1

The end-of-step events on deck E1 (`make_box_case.py INPUT --blocks 2 --periodic-y --no-inlet --ug 0`: two blocks joined by 101 at x = 0.075, 201 on the y faces, 400 elsewhere), ballistic parcels (NoDrag, NoHeat), `run 2 1e-4 10`: a parcel through the 101 face ends in block 2, one through the 201 face wraps, one leaves through x = 0.15 at step 6 with its exit record (x 0.15, age 6e-4, bc 400) and its slot freed.

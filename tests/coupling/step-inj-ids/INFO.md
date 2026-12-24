# step-inj-ids

The ID of a released parcel: the k-th release (k from 0) of site s of a group's S sites is base + s + S k, base the
group's largest ID when its sites started (0 without a population). A site's IDs depend on its own releases only, so
they are the same at every rank count, and the diameter drawn from the parcel's stream (seeded by its family and ID)
with them. Deck built at test time: `tools/make_box_case.py --nx 4 --ny 2 --nz 2 --kv 1 --kt 1 --law 2.5
RosinRammler` (step-inj-train's deck R), face-1 cell (1, 1) rewritten a 402 at 10 m/s and cell (1, 2) a 402 at
5 m/s along the inward normal (gp 0.5 kg/s/m², 600 K), the other two cells 400; NoDrag, NoHeat, N = 3, dt = 1e-4,
400 steps, one thread. The oracle is `tools/inj_tools.release_train` (independent of IGLOO).

| Check | Expected |
|---|---|
| I1 | 60 releases: site 1 every 10 steps from step 11 (39, IDs 1, 3, 5, ..., 77), site 2 every 19 steps from step 20 (21, IDs 2, 4, ..., 42); M = 10 dt gp A = 3.125e-07 kg and 19 dt gp A = 5.9375e-07 kg (1e-12) |
| I2 | d_p = x0 (−ln u)^(1/2.5), u the first uniform of the ID's stream (1e-13): IDs 1, 2, 3, 5 give d_p/x0 = 0.747652, 1.058858, 0.959513, 1.325160; m_p and N = M/m_p (1e-12) |
| I3 | 30 exits (25 of site 1, 5 of site 2), IDs and M (1e-12) |
| I4 | `end.bin` version 4: ID base 0, lastID 77, the 30 parcels in flight |

RED: IGLOO 2.2.0 numbers a release lastID + 1 in site order: 57 of the 60 IDs differ, the first at step 31 (site 1
takes 4, the cell rule 5), and from that row on the diameters are another ID's draws (step 31: 1.447752504163e-05 m
against 1.575614900513e-05 m, 8.1 % apart): I1 and I4 fail; I2 (each diameter its row's ID's draw) holds on 2.2.0 too; its `end.bin` is version 3 (I4).

# step-offer-tie

The gas-order-2 offer (`stepdrive offer p`, p = 1, 2, 3) of parcels on dual nodes (cell centres), each in the dual
cell the face rule gives it: among the cells holding the point, those its velocity points into, then, where it has
no component across a face, those the gas velocity at the point points into, then the one whose centre is closer,
then the lowest index. The gas of both decks is at rest and both are uniform, so the centres around a node are
equally far and, along an axis where the velocity has no component, the lowest index decides: the side the velocity
points to along each axis, the lower one at zero.

Decks: P2D (`tools/make_box_case.py --ug 0 --no-inlet --nz 1`, planar 60 x 5) and A (`../step-deck-a`, 60 x 5 x 5),
gas at rest. Legs: IN (the neighbours of cell (10, 3[, 3]) at their centres, moving toward it), XO (along x only),
ZERO (at rest), RY0 (the centre of cell (10, 1[, 3]) at rest), RX+ and RX- (the centre of cell (1, 3[, 3]) moving +x
and -x), RY0-RING (RY0 with every value of the gas ghost ring set to 1e6 after setup, `stepdrive offer p 1e6`: the
offer fills the ring from the interior before the face rule reads the gas there, so its bound is RY0's). Each leg on
the nodes and with every on-node coordinate moved by -4 and +4 ulp.

On these decks the gas level and the closer centre never decide: the gas is at rest and the centres around a node
are equally far, so the offer's dual cell is the velocity's side or the lowest index. Those two levels are gated in
the steady sweep (`dual-face-tie`: P2V-G+, P2G, P2X-Y0) and in `test_dual_face_rule`.

T1: `r1/offer` equals the closed form (`tools/step_bound.py`'s bound with each parcel's dual cell chosen by the rule)
to 1e-12 at every displacement. T2: the OFFERED line is the same at -4, 0 and +4 ulp.

| deck, leg | closed-form bound B | B with the lower cell everywhere |
|---|---|---|
| P2D IN | 1.0311855557873628e+03 | 5.6822937008762665e+02 |
| P2D XO | 7.8073384876947262e+02 | 5.6822937008762665e+02 |
| A IN | 1.1311089712021672e+04 | 4.1200899423413402e+03 |
| A XO | 6.1882138866557361e+03 | 4.1200899423413402e+03 |
| A RX+ | 4.1594794059798141e+02 | 9.7046999044969289e+02 |

RED on the solver without the rule: 75 failing lines, T1 on P2D IN, XO, RY0, RX+, RX- and A IN, XO, RX+ (P2D IN:
r1/offer 5.6822937008762688e+02 against 1.0311855557873628e+03, rel 4.49e-01), T2 on the six P2D legs (three
different OFFERED lines at -4, 0 and +4 ulp). RED on the solver whose offer reads the ring unfilled: 12 lines, T1 on
P2D and A RY0-RING at -4 ulp (r1/offer 3.3112493895105371e+02 against 5.1510325041716521e+02, rel 3.57e-01;
A 4.1594794059797732e+02 against 9.7046999044969266e+02, rel 5.71e-01), T2 on both.

# plane-200-offaxis — a 200 face of a mesh that is not a wedge reflects

**Purpose.** On an axisymmetric wedge a 200 face is a sector plane (the fold) or the axis face (a reflection), told
apart by the azimuth of its outward normal about the x axis (`faceAzimuth`, above 0.5 a sector plane). On a mesh that
is not a wedge there is no sector to fold into: every 200 face is a symmetry plane, the z-max face of a box whose
cells lie off the axis too, though its normal points along the azimuth about the x axis. Taken for a sector plane, it
would turn the parcel through the wedge angle, 0 there, and leave it past the face.

**Fixture.** `INPUT/solfile.tec` is deck A's (`tests/coupling/step-deck-a`: x [0, 0.15], y [0, 0.05], z [0, 0.05],
60 x 5 x 5 cells, gas at rest at 600 K); `INPUT/bc.txt` is deck A's with face 6 (z = 0.05) retagged 200
(`make_fixture.py`, run once; md5 8121688b03f1006275b3b1c24fd6665e). Two DB parcels of 1 mm (Stokes, τ = 9.1 s; Tp
= Tg = 600 K) from (0.0123, y0, 0.0251) with v (1, 0, 0.3): P1 at y0 = 0.0412 meets the face cell of centre y 0.045,
azimuth 0.669; P2 at y0 = 0.0151, centre y 0.015, azimuth 0.287.

**Gate (`check.py`).** No give-up line; both exits at x = 0.15, y = y0, z = 0.1 − 0.0251 − 0.3 (0.15 − 0.0123) =
0.03359 to 5e-7 m, half the last decimal of the exit record's F12.6 (the path is a straight line: the drag lies along
the velocity in a gas at rest; the plane mirrors it at x = 0.0953); the premise (P1's azimuth above 0.5, P2's below).

**RED** (a 200 face classified by its normal's azimuth on any mesh): P1's face is taken for a sector plane and the
parcel is turned by 0; it stops at the plane, (0.0953, 0.0412, 0.05), the log carrying `no net progress` and `marking
gone`. P2 reflects either way.

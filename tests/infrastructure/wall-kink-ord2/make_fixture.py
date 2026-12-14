#!/usr/bin/env python3
"""Writes INPUT/solfile.tec and INPUT/bc.txt for the wall-kink-ord2 case: a single-layer slab (mesh2D) whose wall,
face 3, is a V with its kink at a node, meshed with a high-aspect first row.

Wall y_w(x) = S |x - XK|, S = 0.1, kink at node i = NX/2 (x = XK = 0.05 m); NX = 20 columns of DX = 5 mm, the
i-lines vertical. The j-lines are the wall shifted up by eta_j = H1 (R^j - 1)/(R - 1), H1 = 10 um, R = 1.3, NY = 24
rows (eta_NY = 18.0 mm): the first row is 500 times longer than high. Faces 1, 2, 4 are 400, face 3 the 301 wall,
faces 5/6 the slab planes (300), LZ = 5 mm.

Under gas-order = 2 the wall row of the dual is bounded by the chord between ghost nodes, ghost = 2 face centre -
cell centre, i.e. H1/2 below the face centre. Across the kink the chord joins the ghosts of the two faces beside it,
DX apart, and lies S DX/2 - H1/2 = 245 um ABOVE the kink node: a strip of fluid next to the wall that is in no dual
cell of the block (the dual covers the rest of the block).

The gas is uniform and at rest (the parcels are NoDrag). Run once; the output is committed."""
import os

NX, NY, NZ = 20, 24, 1
LX, LZ = 0.1, 0.005
DX = LX / NX
XK, S = 0.05, 0.1
H1, R = 1.0e-5, 1.3
GAS = [("rho(1)", 1.0), ("u", 0.0), ("v", 0.0), ("w", 0.0), ("p", 101325.0),
       ("T", 350.0), ("GAM", 1.4), ("R", 287.0), ("mil", 2.0e-5), ("mit", 0.0), ("kl", 0.03)]
TAGS = {1: 400, 2: 400, 3: 301, 4: 400, 5: 300, 6: 300}


def node(i, j, k):
    x = i * DX
    return x, S * abs(x - XK) + H1 * (R ** j - 1.0) / (R - 1.0), k * LZ


os.makedirs("INPUT", exist_ok=True)
nn = (NX + 1) * (NY + 1) * (NZ + 1)
nc = NX * NY * NZ
with open("INPUT/solfile.tec", "w") as f:
    f.write(' VARIABLES ="x" "y" "z"  ' + " ".join(f'"{n}"' for n, _ in GAS) + "\n")
    f.write(f" ZONE  T = Block1, I={NX+1}, J={NY+1}, K={NZ+1}, DATAPACKING=BLOCK, "
            f"VARLOCATION=([1-3]=NODAL,[4-{3+len(GAS)}]=CELLCENTERED), SOLUTIONTIME=0.0\n")
    for comp in range(3):
        for k in range(NZ + 1):
            for j in range(NY + 1):
                for i in range(NX + 1):
                    f.write(f" {node(i, j, k)[comp]:.15E}\n")
    for _, val in GAS:
        for _ in range(nc):
            f.write(f" {val:.15E}\n")

# reader loop order (IO.f90 read_cdp_bc_file): f = 1..6, n = 1..nend(f), m = 1..mend(f); only column 6 is used.
ranges = {1: (NY, NZ), 2: (NY, NZ), 3: (NX, NZ), 4: (NX, NZ), 5: (NX, NY), 6: (NX, NY)}
nrow = 0
with open("INPUT/bc.txt", "w") as f:
    for face in range(1, 7):
        mend, nend = ranges[face]
        for n in range(1, nend + 1):
            for m in range(1, mend + 1):
                f.write(f"   {1:6d}{face:6d}{m:6d}{n:6d}{1:6d}{TAGS[face]:6d}\n")
                nrow += 1
print(f"INPUT/solfile.tec: {nn} nodes, {nc} cells, {len(GAS)} cell-centred variables")
print(f"INPUT/bc.txt: {nrow} face cells, tags {TAGS}")

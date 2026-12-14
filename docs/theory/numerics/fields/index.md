# Deposits on the Gas Mesh

A parcel deposits, for each residence in a cell, what it carried in minus what it carried out
([What the Gas Receives](../../physics/coupling.md)), and the moments of its averaged state
([Euler Fields](euler-fields.md)). At the first gas order it deposits on the geometry cell that holds it. At the
second order it deposits on the gas dual mesh, and the deposits are then reduced to the geometry cells.

## Second order: from the dual mesh to the cells

At the second gas order the parcels deposit on the gas dual mesh, whose cells surround the mesh nodes. The deposits are
then reduced to the geometry cells **conservatively**, since they are rates (kg/s, N, W), not densities. Each geometry
cell $c$ collects, from every dual cell $d$ its octants touch,

$$
S_\mathrm{geo}(c) \;=\; \sum_\mathrm{oct} \frac{V_\mathrm{oct}(c)}{W(d)}\, S_\mathrm{dual}(d),
\qquad
W(d) \;=\; \sum_{\text{(cell, octant) touching } d} V_\mathrm{oct},
$$

so the weights of each dual cell sum to one over the geometry cells that share it, and
$\sum_c S_\mathrm{geo} = \sum_d S_\mathrm{dual}$ **exactly, on any mesh**. Dividing by the cell's own octant sum instead
would be a volume average: right for an interior dual cell, but it would keep only ½ (face), ¼ (edge) or ⅛ (corner) of
a boundary dual cell on a Cartesian mesh, and so discard most of the deposit exactly where an injected spray puts it.
The assembled weight is used rather than the clipped dual volume, so that a conservation identity does not depend on
an approximate geometry.

## Block interfaces

The dual cell of a node on a conformal interface (101) straddles the face, and each block holds only the octants on its
side; the dual cell of a node on a periodic face (201) is split the same way, its other half one period away. At the
second gas order the halves are joined: the dual cells of every face node, matched through the face's orientation (for
a periodic face, modulo the period's offset $\mathbf t$), form one **node class**. The face's ghost nodes sit at the
partner cells' centres (brought back by $\mathbf t$ across a period), the dual metric is assembled without a clip
normal to the face, and every member takes the class's summed octant volume $W$, so that the weights sum to one over
both sides. Before any field is reduced, every member takes the class's source sum and, for the Euler fields, the
class's amount over that volume, $\sum_m V_m q_m / W$. Each block then reduces the share of its own octants, and the
two blocks together reduce what one block would.

The integration still ends a step at the block face, and at a periodic face, where the parcel is moved
([Following a Parcel](../tracking/following.md#crossing-a-block-interface)). The source and the Euler densities add over the cut. The velocity
and temperature numerators, arc-length means over a step times its residence, differ from those of the uncut step at
second order: a cut at the fraction $f$ of a step over which the speed and the transported quantity change by the
relative amounts $\varepsilon$ and $\eta$ changes the numerator by $-\varepsilon\eta\,f(1-f)/4$ of itself, to leading
order. On a curved mesh the octant sum $W$ differs from the dual cell's metric volume $V$ (the octants about a node and
the dual cell are different regions): next to the face the two blocks then differ from one block by up to that ratio
($7.6\times10^{-5}$ on the wedge of the two-block test).

## Chimera overlaps

A parcel deposits into the block it is tracked in. On a mesh with chimera (overset) faces the gas solver keeps a copy
of the overlap in each block, so every deposit cell $d'$ of a block $t$ takes the parts of the other blocks' deposits
made inside $t$, split by the exact intersection of the cells:

$$
S'(d') = S(d') + \sum_{d} W(d \to d')\, I(d, t), \qquad W(d \to d') = \frac{|d \cap d'|}{|d \cap t|},
$$

$\sum_{d'} W = 1$, and $I(d, t)$ the part of $S(d)$ made inside $t$: all of it when $d$ lies inside $t$, none when
outside, and when $t$'s boundary cuts $d$ the sum over the steps in $d$ of each step's deposit times the fraction of
its chord inside $t$ (the deposit taken uniform along the chord). The Euler densities move with the amounts,
$q'(d') = q(d') + \sum_d I_q(d, t)\,\big(V(d) W\big)/V(d')$. The mirrored part of each block is reported per sweep, so
the total counted once is the sum of the final source over every block minus the mirrored parts, exactly
([Connected Faces & Ghost Nodes](../../../user/reference/connected-faces.md#chimera-faces-102)).

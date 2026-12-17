# When do the four top windows communicate?

**Predictions fixed on 16 December 2026, before the slab sweep.**
Use the [original model and probes](protocol.md). Take the free pieces
of the top face, one anchor per piece. Retain all 27 obstacles while
the volume available to the probe center grows from the face $z=d$
to the slab $d-h\le z\le d$. Paths must stay inside the block. Do
any of the six pairs communicate before the others?

## Geometric prediction

Write $b_x,b_y$ for half the grid spacing along each horizontal
axis and $R=1.25+r$ for the expanded radius, all in Å. In the
original block $b_x=b_y=2.5$. At the two probes with four top
windows, choose the centers $(\pm b_x,\pm b_y,d)$.

A path changing the sign of $x$ must cross $x=0$. At any such
point in the slab, a site in the top middle row is within squared
distance $b_y^2+h^2$. This covers the entire separator up to and
including $h_x=\sqrt{R^2-b_y^2}$. Just deeper, a horizontal segment
between adjacent centers projected to the floor at fixed
$y=\pm b_y$ clears that row and all other sites. The two vertical
legs are free because $b_x^2+b_y^2>R^2$. The construction works
in the top half of the first layer and persists as the slab grows.
Exchange $x$ and $y$ to obtain $h_y=\sqrt{R^2-b_x^2}$.

Each of the two pairs changing only $x$ first communicates **above**
$h_x$ in depth, each of the two changing only $y$ above $h_y$.
Both diagonal pairs require both changes and can use two adjacent
passes above $\max(h_x,h_y)$. Tangency always blocks passage.
The central vertical line is still blocked at the transition.

| Probe (Å) | Top pieces | Prediction for the original block |
| ---: | ---: | --- |
| 0.625 | 1 | One continuous free surface, no pair to join |
| 1.250 | 4 | Four separate at zero depth, all six pairs connected at every positive depth |
| 1.875 | 4 | Four separate through 1.875 Å, all six pairs connected beyond it |
| 2.500 | 0 | No pair, eight enclosed regions in the block |
| 3.125 | 0 | No pair, no free region |

The four lateral passes form a cycle. A common threshold follows
from the geometry. It does not locate a single four-way junction.

## A nearby two-stage control

At 1.875 Å probe radius, multiply all $x$ coordinates and the two
$x$ limits by $63/64$. Keep every other coordinate, radius and
probe setting. The spacing along $x$ decreases by 0.078125 Å.
Now $h_x=1.875$ Å and $1.875<h_y<2.03125$ Å. Predict four groups,
then two pairs at fixed $y$, then one group. The first interval
gains two connected pairs and the second gains four.

## What would refute this?

Select a maximum minimum-power vertex per free face piece, breaking
ties lexicographically. Estimate the partitions from the steric model
alone. Bisect the full 10 Å depth range with at most 48 rounds,
first to a width of 0.15625 Å and then to $10^{-8}$ Å. At the
coarser width both 1.875 Å runs should show a single change between
1.875 and 2.03125 Å. Preserve all pairs in a common interval without
ordering them. Only the finer sweep should separate the two stages
of the edited block. Compare both bounds with the predicted squared
depths for every pair.

Independently reconstruct each distinct positive-depth endpoint of
a change with the power-cell validator. Check the partition of the
anchors, including the two different paths around the central obstacle.
For zero thickness use the face proof and full-hull opening identities.
Compare the original DFND witness partitions and trace the selected
patches to the physical openings and their public parent in each
unclipped model. Keep public mouth counts separate. A conflict in
any partition, identity or bound requires review before changing DFND.

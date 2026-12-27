# When three pockets each reach part of the same pose

26 December 2026 · [#39](https://git.uibcdf.org/MolI/topomt/issues/39)
· Baseline `03161d52` · Follow-up to the
[prism and batch controls](pose_reach_study.md#asymmetric-gates-and-the-triangular-prism).

## Protocol before intersection measurements

Keep the prism, three upper anchors, 9/64 nm probe, SciPy/Qhull and
single-worker Python DFND. The earlier pose lay inside three probe
bodies. Here **all three pockets must intersect the same ball partially**.
The initial source inspection and a feasibility check of the reference
inequalities informed these choices. Freeze them before measuring reach.

Use a single ball of radius $t=1/128$ nm at $q=(0,0,z)$ in the
original center hull. For each selected pocket recover the feature ID
from its free anchor. The estimator receives neither those points nor
the expected covering sets.

| Control | $z$ (nm) | Prediction |
| --- | ---: | --- |
| Upper | 191/2048 | Every point has at least two owners. Each pair has a positive exclusive part and the three owners overlap. |
| Lower | 19/256 | The three reached portions are pairwise disjoint. A positive volume remains unreached. |
| Lower with clash | 19/256 | Add a reference atom at $(0,0,29/512)$ nm of radius $1/64$ nm. Keep all individual hits. Remove precisely the clash lens from the unreached part. |

The lower control with the extra site has source digest
`097fd0479bef8d0254decdeb322ba97bfacba31cb4031a28d2a7dd57bd8d8c5a`.
Its anchors can have different IDs. Compare corresponding sectors.
Require all marginal volumes, the eight exact owner sets, the union,
the shared volume and the fixed-space balance to enclose the independent
values within $10^{-8}$ of the full pose. Inspect the common uncertainty
before and after refinement. A broad valid bound is an unresolved result.

## Independent geometry

Retain the original proof that three radial rectangles block
communication between the three vertex sectors. Also close the entire
horizontal plane at $z=1/8$ nm inside the hull. Each half-sector in
this plane has projected vertices $0,M,V$ where $V$ is the outer
vertex and $M$ an adjacent edge midpoint. Cut the triangle at $V/2$
and $(V+M)/2$. The expanded obstacle below $M/2$ contains every corner
of the quadrilateral on the axis side. The expanded vertex obstacle
contains the remaining triangle. Check these inequalities exactly.
Thus each selected component stays above that plane in its own sector.

On the top face the two adjacent expanded midpoint obstacles intersect
in a pair of points. Approach the one facing $V$ from the free side by
moving along their perpendicular bisector, using a 120-bit upper bound
and one extra grid step. Verify the entire straight segment from this
rational witness $w_i$ to its anchor against every expanded sphere.

For any admissible center $v$ in this component and target $y$ in
the pose, certify $(y-w_i)\cdot(v-w_i)<\epsilon$ with
$\epsilon=2^{-90}$ nm². For each of the eight corners of the pose box
clip the upper sector to the opposite inequality. Split by the
bisector of the two midpoint obstacles. Enumerate the vertices of
each resulting convex polyhedron by rational plane triples. All its
vertices must lie strictly inside the nearer expanded sphere, proving
the exclusion by convexity. Linearity then extends the bound to
the entire box. The calculation uses no DFND source enclosures.

On the target, the actual sweep lies between concentric balls about
$w_i$ of radii $p$ and $\sqrt{p^2+2\epsilon}$. Integrate their lenses
by the two-cap formula. For a pair of witnesses with midpoint $m$,

$$
\frac{|y-w_i|^2+|y-w_j|^2}{2}
= |y-m|^2+\frac{|w_i-w_j|^2}{4}.
$$

In the upper control the maximum is below $p^2$ for each pair.
Two owners cannot both miss a point. For pose volume $V$ and
individual hits $L_i$, the volume reached by exactly the other two
is $V-L_i$. The triple is $\sum_i L_i-2V$. In the lower controls
the minimum exceeds $p^2+2\epsilon$ for each pair. Only the three
singletons contribute to the union. Check that the extra atom
intersects the pose inside the hull, independently integrate its cap
pair and count that overlap once.

## Memory protocol

Use fresh Linux processes with one numerical thread and a common
captured asymmetric gate control. Repeat the four poses of the
[earlier batch](pose_reach_study.md#four-poses-on-the-same-source)
in small batches. Separate the working set after capture from the peak
while evaluating and retaining all results. Compare batch and separate
calls, including an exact check of the returned records. Keep repeated
poses distinct. Start with one, four and eight poses and increase only
if the measurements and host pressure permit.

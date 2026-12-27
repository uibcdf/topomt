# Simultaneous reach and missed space inside a pose

26 December 2026 · [#39](https://git.uibcdf.org/MolI/topomt/issues/39)
· [Prism baseline](pose_reach_prism.md#measurements) at `8f7f473a`.

## Controls before measuring intersections

Retain the previous negative control, its original three anchor
matches and its precision requirement. Use the rational center hull,
SciPy/Qhull, the Python DFND backend and one worker. The probe has
radius $9/64$ nm. At $q=(0,0,43/512)$ nm a ball of radius $t=1/128$
nm has a neighborhood reached by all three pockets and one missed by
all three. In the original zero-cut calculation even the directional
test leaves the full distribution unresolved. Keep that option intact.

1. Recover all eight disjoint owner classes, the three marginal hits,
   union, shared volume and fixed pose balance at zero target cuts.
   Require agreement with the complementary calculation below and
   widths within $10^{-8}$ of the full pose. Require positive lower
   bounds for triple and empty sets. The other six signs remain open.
2. Repeat for five overlapping balls with radii $r=1/256$ nm and
   centers $q+(0,0,kd)$, $k=-2,-1,0,1,2$, $d=1/512$ nm.
   The same enclosing box and independent source proof apply.
   Each additional ball extends the union by a central slice of
   thickness $d$ through one sphere. Check the full volume against
   $4\pi r^3/3+4\pi(d r^2-d^3/12)$. Keep all overlaps single-counted.
3. Check projection onto two selected pockets, a clipped reporting
   window, reversed IDs, a deliberately unattainable precision request
   and the cases of coincident, nested and tangent witnesses. Preserve
   the previous result outside the supported intersection order.

### Larger control fixed after the first two poses

The five-ball chain occupies less volume than the original ball.
Inspection of the three independent witnesses suggested a longer
pose. Before measuring that pose, fix 17 spheres of radius $t$ at
$q+(0,0,ks)$ for $s=3t/2$ and $-8\le k\le 8$. The central sphere
repeats control 1. Predict complete triple reach on every additional
upper sphere and no reach by the selected pockets on every additional
lower sphere. Verify the former with free witnesses and the latter
with the excluded-source bound on the nearest lower sphere. All three
source sectors lie above the lower spheres, so translating farther
down only increases the distance. Check hull and clash separately.

Only consecutive spheres overlap. Each end should add exactly
$8\pi(st^2-s^3/12)$ to its respective class, with no change to the
other six absolute volumes. The total should be $125/8$ times the
initial volume. The joint budget remains $10^{-8}$ of the full pose.

## Complementary calculation

Use the [sector and obstacle proof](pose_reach_prism.md#independent-geometry)
to obtain three rational witnesses independently of DFND's source
clouds. Let $E(J)$ be the volume in the enclosing box outside all
balls in $J$. For pose balls $P$ and witness balls $J$, the pose
volume **missed** by all members of $J$ is

$$M(J)=E(J)-E(J\cup P).$$

Compute $E$ using minimum power cells from the reference validator's
plane triples. Subtract the classes with more misses to recover the
eight exact sets. Allow the volume of all three thin outer shells
from the witness proof as an error on any class. Check the single
ball marginals independently by the two-cap formula.

The estimator will instead measure **intersections** with maximum
power cells on the clipped pose. The two calculations share the
validator's bounded face integral. The source construction, cell
enumeration and set accounting are different. Retain this limit
on independence when interpreting agreement.

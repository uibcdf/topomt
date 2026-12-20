# Separate an interior join from wall continuity

Split the frozen symmetric floor into its left and right halves.
Duplicate the middle row so each half keeps all the atoms surrounding
its depression. Shift each half and its two roof sites outward by
$3/2$ lattice spacings. Keep the original radii, probe and lattice
spacing. The joined center hull is rectangular. The two banks of
expanded floor balls are distinct obstacles within it.

## Predictions from the geometry

In lattice units each basin keeps height $3/4$. Its center shifts
with its bank to $(\pm5/2,0)$ in the footprint. Every route between
those positions crosses $x=0$. The nearest possible floor center
has horizontal distance $3/2$ and expanded radius $5/4$. The roof
sites are farther from that plane. Consequently each center in the
middle plane has at least $1/4$ spacing of extra radial clearance
from every expanded ball. This value is attained at the floor-hull
edge of the plane and is an infimum for interior points. The plane
has one full free rectangular section throughout the hull. A route
bound to the wall, or to a wall layer thinner than this gap, cannot
bridge the two depressions. This exclusion uses every atom, including
the roof sites and any atom absent from a wall-area inventory.

Lift the two basin witnesses by the registered small offset above
their wall heights. Check a polyline up from both positions to
$z=3/2$ and across at that height. Require whole-segment clearance.
Independently check the full-hull connection and inventory with the
power-cell validator. Keep the basin landmarks and dividing plane
out of the native negative test.

## Native prediction and controls

Build the strict DFN and extract the positive-area wall inventory.
Use overlap components of all expanded balls to locate the two floor
banks. Find the lowest basin in each bank's projected wall chart.
Require positive native wall area from the predicted witness supports.
Check interior passage between the two inferred points, then replay
the independently verified route through the same strict graph.

For each supplied wall-layer thickness, dilate all expanded balls by
that thickness. Use exact closed-ball intersection tests to assess
whether any obstacle group can contain both wall supports. Different
groups certify separation within the layer. A common group leaves the
wall path unresolved. Require separation at 0 and $1/5$ spacing and
an unresolved result at the tangent threshold $1/4$. Also require an
unresolved result from this test on the original continuous floor,
whose passes were established by the independent wall-height study.
This contrast keeps the negative result distinct from positive wall
continuity evidence.

Run Python and Rust clipping on the same SciPy/Qhull geometry. Use
one idle-priority CPU, one numerical thread, 4 GiB address space and
120 CPU seconds with 135 seconds elapsed per stage.

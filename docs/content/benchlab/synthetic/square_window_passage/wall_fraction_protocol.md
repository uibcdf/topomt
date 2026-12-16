# Test of wall fraction along a passage

## Prediction

Compare the four added layers at the entry with the same layers
redistributed around a central gap. Interchanging gaps should preserve
both the curved wall area and the open hull area. The middle 3 Å should
have a higher fraction of wall when the long gap lies near the exit.
Check this prediction at each radius and on a second grid. Keep the
[side escape test](protocol.md) independent of the area measurements.

## Geometry and scope

Use the [same prism and source IDs](protocol.md) for all nine arrangements
at 0.40 Å. Repeat the paired four-layer test at 0.20 and 0.55 Å. At
each radius the expanded sphere radius $R$ satisfies $a<R<\sqrt{2}a$.
The central axis stays clear. At fixed height, moving toward the axis
increases the distance to the nearest corner of the nearest occupied
layer. Every free position thus connects to the axis. The boundary in
each gap depends only on the distance to the closer of its two layers.
Both arrangements have four short gaps and one long gap, with identical
end windows.

Measure the boundary of the space available to the probe **center**.
Let $W$ be the exposed area of expanded spheres inside the hull, and
$H$ the free area on the hull, including all physical openings. Keep the
two areas and form $W/(W+H)$ when the denominator is positive. Count
each patch once. Exclude the artificial cuts between bands. Never add
the atomic contact area or the areas of internal mesh faces.

## Spatial checks

Distance $s$ along this straight route equals $z$, in Å from the entry.
Use half-open 3 Å bands centered at multiples of 3 Å and then shift
their centers by 1.5 Å. Compare $[6,9)$ on the shifted grid and
$[4.5,10.5)$ on the original grid. Pool areas before dividing. Keep
the exit face at 15 Å in the upper band on the shifted grid. It
contributes to the total even though that band has no interior volume.

Check the sum of every atom's wall and of the free volume against an
uncut integral. Reconstruct the open area in each band independently
from the physical opening patches of the strict DFN. Compare whole
components with the archived well, groove, tube and lattice measurements
at their original radii. Keep distinct parents separate. The study
sets no threshold for changing a topographic feature.

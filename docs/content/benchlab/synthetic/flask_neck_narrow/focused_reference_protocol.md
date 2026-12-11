# Check access with a covered surface and an axial path

The full narrow-flask topology run reached its bounded CPU budget.
Use exact certificates of the chamber-access question on the same
frozen models and probe. Keep the complete native inventories as
observations.

For the narrow flask, construct the checked convex hull of the
original centers with y at most 8.5 Å. This selects the chamber and
the first neck ring before the next layer. The origin must lie
strictly inside this surface and fit the probe. Check every facet
triangle for coverage by the expanded balls. An atom whose ball
misses the triangle's axis-aligned bounding box is irrelevant to
that triangle. Use all remaining atoms and exact clipped power
regions on the face. A fully covered boundary separates the
fitting origin from the exterior of the atomic-center hull.
Retain uncovered faces if this certificate fails.

For the wide flask, independently check the entire straight segment
from the chamber center to its positive-y intersection with the
full atomic-center hull. A strictly free segment certifies exterior
access. Retain the neck and hull anchors and the results of the same
axis check for both inputs. Compare the checked chamber state to
both native backends and to the public chamber feature. The focused
reference qualifies access at the tested probe. The full physical
component inventory remains outside its scope.

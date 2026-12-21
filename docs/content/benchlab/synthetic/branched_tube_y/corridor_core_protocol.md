# Locate a junction from the geometry of its three approaches

Evaluate one captured strict three-mouth component at a time. Keep the
construction center, named end landmarks and original graph-hop
estimator out of prediction. Each mouth supplies a strictly free hull
patch witness with greatest wall clearance among its native witnesses,
and an inward direction from the sum of the oriented carrier face area
vectors. Unstable or incompatible face directions leave the mouth
unresolved.

At half, one and two probe radii inward, cut parallel sections with
that normal. First follow the segment from the preceding accepted
station toward the projected mouth witness. If it is obstructed, try
the free centroids of the independently connected section pieces and
require exactly one visible piece. For either route, require that
the accepted centroid lies on the selected free patch, that a segment
connects it to the preceding station, and that the section patch has
no free contact with the outer hull polygon. Use the independent
clipped power cells to audit this last condition. Report any failed
station and the reason.

Fit two centers independently from the three approach lines between
the first and second sections, and between the second and third.
Minimize the sum of squared perpendicular distances to those lines.
Require a full-rank fit, a forward continuation from every measured
approach, and maximum line residual no larger than half the probe
radius. Check the center and every segment of each full polyline
against all expanded atoms and recover their original hull opening
and finite component. Preserve both successful fits as alternatives.

For each accepted center propose sections one and two probe radii away
along its last checked segments. Test these alternatives with the
existing direct terminal incidence criterion and independent topology
reference. Check whether each admitted center contains the geometric
anchor and, afterward, the reference origin. Replay the previously
frozen Y sections with the new observer and preserve their original
cut outcomes. No fit agreement or topology criterion creates a new
feature entry in this study.

Test both Y radii at 2.35 and 2.40 Å, the displaced unequal fork and
its matched narrowing. Use the established 2.5 Å point budget in the
Y and the independent center voxel in the lattice cases. The matched
bend is the two-mouth control. Also reserve an unequal fork with a
dogleg in its west arm. In lattice coordinates replace the west
segment with (1,-1,0), (-1,-1,0), (-1,-1,-1), (-3,-1,-1).
Keep every other atom and geometry rule from the original
unequal-fork recipe. Verify three original openings, one connected
free region and the same direct three-arm incidence at the center.
A straight inward extrapolation is allowed to abstain on this case.
If accepted, score it by the same voxel and all-atom route criteria.

Run with the captured strict Python and Rust backends. Persist the
scientific result on the original parent, with the positions, sources,
checked routes and unavailable alternatives.

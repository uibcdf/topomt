# How much space does a graph cut claim?

**Follow-up fixed on 16 December 2026, before measuring the supports.**
Use the {download}`original Y and bend protocol <junction_v1/protocol.json>`,
the {download}`graph cuts <fugitive_walk_v1/extent.json>` and the
{download}`regional volumes <junction_profiles_v1/profiles.json>`. Keep the
2.4 Å probe on the Y and the 1.4 Å probe on the bent tube. Rebuild
the native graph and check its identity before reusing any region ID.

## Compare all three cuts

The 31-region band and the two ways of thinning it to 7 or 8 regions
are fixed. Both smaller cuts miss the construction origin. Each keeps
six common regions and excludes at least one region retained by the
other. We predict positive volume on **both** sides of this difference.
Test whether even the smaller cut in node count claims less volume.
Keep any disconnected remnants without an opening separate from the
three terminal arms.

Measure full probe-center support along all three Cartesian axes.
In each tetrahedron clip by the atomic power cells. In one cell,
clearance is determined by its owner. On a slice at fixed coordinate
the maximum squared distance from that owner occurs at a vertex,
so an open slice has a free point on a cell edge. Bound the limits
of free edge intervals, including any sphere intersections. Reject
split carriers in this experiment. Report extrema as bounds on the
closure, without allowing contact. Witness coordinates alone would
underestimate extent and tetrahedral corners would include solid.

## Follow the three arms

For each cut use the mean of its free region witnesses as a trial
center. For each opening take the direction from that center to the
mean witness of its incident regions. Use its largest absolute Cartesian
component with its sign. Abstain on tied, zero or duplicate directions.
This restriction tests a block of space aligned with the input axes.

From the trial center step out along each direction in 1 Å increments,
then repeat at 0.5 Å. A transverse plane qualifies when

- every wet region outside the corresponding residual arm lies strictly
  on the central side, using the full extent bounds,
- the complete carrier triangles of that opening lie strictly beyond it,
- the plane cuts the free space in exactly one connected piece.

Require two consecutive qualifying samples. Keep the first plane of
the first such pair. Report a missing pair as unresolved. This measures
persistence on a sampled grid. No interpolation is assumed.

If three planes qualify, intersect the three inward half-spaces with
the original hull. Check the free region count in that intersection
and in each outward cap, and check ownership of all original openings.
A path to a terminal must cross its plane. The exclusive arm condition
prevents any path around a gate through a different arm. Keep failed
tests and unresolved reconstructions visible.

Compare the incident corridors and measure the accessible volume
inside each reconstruction. For each pair of boxes $A,B$, compute
$V(A)+V(B)-2V(A\cap B)$ on the original free space. Use outward
bounds and require a width below $10^{-6}$ Å³. Our question is
whether both orders recover the same support and whether the
conclusion persists at both spacings. Retain differences without
selecting whichever center is nearer the known junction.

## Reveal the landmarks last

Repeat the original graph bands at half-widths 4–6 and 5–7 Å around
each trial center. Keep physical separation of the reference sectors
outside the inner cube distinct from the graph test. Check the three
distal anchors, center fit, Euclidean center error (2.5 Å) and farthest
region witness (4 Å). Apply the witness test to the entire proposed
cut. The earlier [four-arm study](../four_arm_crossing/protocol.md)
also recorded a different, 2.5 Å witness test. Preserve both records.
Check the construction origin and the three distal anchors against
each reconstructed volume. Replay the original bent control with its
two terminal arms and separate one-mouth pocket. Do not infer a fork
from that pair.

A failure of localization is a study outcome. A changed graph,
conflicting ownership or a disagreement with independently checked
geometry requires review before any change to DFND or `Topography`.

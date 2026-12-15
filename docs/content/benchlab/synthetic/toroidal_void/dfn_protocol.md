# Can the strict DFN itself detect winding?

The [geometric test](circuit_protocol.md) has already returned a
9-segment circuit at 0.53 Å, with a limiting radius near 1.02906 Å.
The complete clipped graph has cycle rank 175 at 0.53 Å and 11 at
1.4 Å. One component winds at the smaller probe and none at the
larger probe. The archived native graph sizes are also known.

Before tracing the selected route, run a second search on the strict
DFN at both probes. Give this search the z axis, atomic positions and
native witnesses. Withhold geometric stations, reference anchors and
the ID of the winding component. Work on a bipartite graph of native
regions and permeable patches. Require two-sided patches, no seams
and no mouths in this control. Preserve all regions including isolated
ones. Compare the current Python and Rust runs.

For each incidence, consider the straight segment between region and
patch witnesses. Check clearance. Even when it fails, angular change
is unambiguous if the entire supporting tetrahedron misses the axis.
Any connection within that convex carrier has the same net angular
change as the segment. Retain the distinction between a witness to
winding and a physically traversable polyline. If a carrier meets
the axis, flag it and withhold an exhaustive negative conclusion
for that component. A strictly clear connection can still supply
positive evidence. Never count graph cycles alone as winding.

Expect one winding component at 0.53 Å and none at 1.4 Å. Compare
ownership against the reference representative and the geometric
circuit only after the graph search. Recheck both directions and
the closing station on the selected physical circuit. A discrepancy
requires discussion. Use the same bounded work policy as the first
search. This is a test with a specified axis, not axis discovery.

# Do missing hull stations explain the short passage?

This follow-up comes after the [registered search](corridor_protocol.md).
Frozen records for 1.4 Å and 2.2 Å respectively have SHA-256

- `f2bc681f3b85c7b6cebca5e58ead28bc40e0f97228f13e82650b435a9150b5a4`
- `c37f44f2f9a7041212efc282689b2c52b72c70edca1a89425a5d743d90251136`

The bend proposal returned the same widest candidate at both probes,
with a limiting radius near 2.36549 Å and an upper bound near 2.56663 Å.
It missed the known short passage at 1.4 Å. The earlier path projects
within 0.12 Å of the axis. A route near the hull can use parts of a
Voronoi edge whose uncut ends lie outside the allowed domain.

Reconstruct the nearest-site cells clipped to the original hull.
Start from the atoms, retaining no reference interior stations.
Independently recover all vertices and edges from supporting planes
and check every omitted inequality. Preserve the same terminal points,
objectives and winding convention. Compare the automatic and supplied
endpoints separately. Keep paths with unsuccessful or unresolved
alternatives visible. Treat passing near the axis as a warning
against interpreting projected turns as a topological invariant.

Expect a shorter low-probe path that uses the clipped network and a
winding route at 2.2 Å. Test whether any extra path needs the new
boundary vertices. Measure the minimum on every complete edge.
For the upper test give each terminal the whole set of its hull
triangles. Use the validator's convex-cap argument to test whether
any path at the candidate minimum could join the terminal supports
with strictly positive clearance. Confirm a matching lower witness
by exact segment checks. Otherwise report the remaining interval.
Trace the automatic results on the original DFN in both directions.
Keep the previous work budget per stage and bound the cell experiment
to 384 sites, 48 retained planes and 128 vertices per cell.

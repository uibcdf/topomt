# Does an interior cut tighten the bound?

This follow-up uses the automatic bend result
(`opening_points_v1.json.gz`, SHA-256
`415a5870053284c07b0547820ac1c98332562283d6506d03929a5b9f9122d40b`).
Its 2.88658 Å route falls short of the 3.05067 Å opening bound.
Try to narrow the gap before moving to other systems.

Use only the original 1.4 Å hull and spheres, the two complete sets
of terminal faces and the automatic choices. Keep the supplied curve
and original fixed endpoints out of the search.

1. Allow unrestricted motion within every tetrahedron. Bound the
   clearance on every shared triangle from its three corners.
   Find a separating set of triangles. Verify the tetrahedral
   covering and all terminal attachments. Expect a tighter bound
   than either mouth gives alone.
2. Try to reach the bound with a polyline using centers of empty
   spheres in the hull and the automatic endpoints. Measure whole
   segments against all 144 atoms. Reject any obstruction. Recheck
   incidence in both directions for a new winner.
3. If both bounds agree exactly, verify the upper certificate and
   the lower witness independently of the search. Otherwise retain
   the interval. Report the contact convention, limiting atoms and
   any uncertainty. Maximizing the smallest radius does not require
   a unique or smooth line.

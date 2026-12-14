# Can two mouth distances guide a probe around a bend?

**Exploratory follow-up, 14 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179)**

The straight control and the supplied bend have already been seen.
The chord joining the mean supports fails on the bend. Register this
additional rule separately. It uses the existing graph, opening and
region witnesses and original atomic coordinates. Withhold the checked
polyline and its endpoints during construction. This is a development
case. An independent test of transfer remains necessary.

1. Consider a finite component with two distinct openings. For each
   opening use its patch witness with the largest clearance from the
   source balls, keeping the lowest patch ID on an exact tie. This
   convention proposes a point and can depend on the mesh.
2. Compute shortest interior crossing counts to each opening's
   incident regions. Let D be the minimum crossing count between
   those sets. Abstain for D = 0. For distances a and b use progress
   (a − b + D)/(2D). This puts every shortest path at the same
   progress for a given step and reverses under exchange of the ends.
   It can also pool unrelated points on loops or lateral branches.
3. Try 1, 2, 4 and 8 segments. At every interior station j/n, average
   region witnesses within 1/(2n) in progress, including exact ties.
   Round only these trial coordinates to the nearest multiple of
   2⁻⁴⁰ nm. Keep boundary witnesses exact. Skip empty or degenerate
   proposals. Test every segment on the received physical model.
4. Preserve all trials. Starting with the coarsest successful proposal,
   replace it only on a resolved increase of minimum clearance.
   Verify component and opening incidence and the entire ordered
   passage in both directions for the selected route. Report any
   failure. A successful route need not be central, smooth or optimal.

At 1.4 Å expect a blocked direct chord and at least one successful
piecewise linear proposal on the 120° bend. At 3.0 Å expect no eligible
pair. Neither result may change the earlier prediction, the DFN or
the public classification. Compare the selected geometry with the
supplied route only after selection. A later centering experiment should
measure radial improvement separately from the cost of graph traversal.

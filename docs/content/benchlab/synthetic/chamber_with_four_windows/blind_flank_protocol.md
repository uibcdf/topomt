# Add a blind branch just beyond the east window

The [previous expansion](window_expansion.md) added volume to an arm
while preserving its unweighted graph. Use the original long straight
arm and vacate the north flank at the first station beyond the east
window. This tests an exterior branch that can change the graph.
{download}`Registered geometry and probe radii <blind_flank_input_v1.json>`

## Physical qualification

Remove the atom at `(5, 2.5, 0) Å`. Preserve the positions, radii and
source IDs of all other atoms. The central box, the four window planes
and the original hull retain the same coordinates. At a probe radius
of 0.9375 Å, expect a strictly free lateral centerline from
`(5, 0, 0) Å` to the vacant site and four distinct exterior mouths.
The removed exclusion sphere lies far enough from the central box
that its open accessible set is identical to the straight arm's.

Check the branch in the clipped box `[2.5, 7.5] × [1.25, 5] × [−2.5, 2.5] Å`.
Expect one connected free region and one boundary patch, containing the
anchor `(5, 1.25, 0) Å` on the lower-y face and connecting to the vacant
site in the interior. Test the boundary independently of the DFN.
Check the full hull and the central box at 0.9375, 1.25 and 1.328125 Å.
At the last two cuts, require the central boundary to seal before
comparing the selected sealed chamber. Preserve any failed check.

## Compare the graph rules

Freeze the strict Python and Rust predictions on the unlabeled graph
with the existing straight-arm calibration before measuring physical
volumes. Compare open nodes, adjacencies and mouth incidences with the
straight control by source-atom supports. A new carrier can also arise
from a changed tessellation, so the independent lateral path and clipped
branch certify the physical change. If supported, locate which native
region contains the branch anchor and whether its carrier lies outside
the chamber. A missing or ambiguous lineage remains an explicit outcome.

Measure captured, missed and excess volume for both relative-profile
policies and for the union of regions added by including equal votes.
Record every initial hop tie, its relative-profile vote and its interior
and exterior volumes. An equal vote with positive certified exterior
volume establishes an inclusion cost in this geometry. If there are no
equal votes, or their exterior volume is zero, record what the branch
did to the graph and which votes occurred. Keep interval uncertainty and
any unresolved allocation visible. The public rule remains under
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).

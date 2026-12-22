# Compare continuous route coverage on the paired cubic lattices

21 December 2026 · Base `333cf81e` · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)

Reuse the original regular and displaced inputs and their received 0.4 Å
probe. Use the same line in both fixtures, with `y = z = −0.275 nm` and
the direction of increasing x. This extends their seven previously fixed
stations to the actual ends of each structure. Clip the line to the
independently checked hull. The endpoints in the two models differ because
their hulls differ. Verify the entire clipped segment with the exact steric
model before querying DFND. Assign each physical end the original support
facets containing its clipped endpoint. Retain all other facets as sides.

Use the frozen [route coverage policy](route_window_coverage_protocol.md)
with one probe diameter, the same dyadic refinement, and the original patch
ownership. Confirm the previously qualified 49 physical openings and the
public family and Mouth counts for each captured result. Keep all opening
and support identities in the archive. Every comparison uses one CPU worker.

For each observed inner or outer window test the four transverse rays
from its station in the ±y and ±z directions, starting with +z to connect
with the earlier survey. Intersect the ray with the exact hull and check
the full segment for clearance. A strictly free segment to the interior
of a lateral facet supplies independent positive evidence. When those
four directions supply no such witness, retain the connected-window
result and its actual hull evidence. This transect bounds local exposure
along the selected route. The earlier wall and whole-component results
retain separate scopes.

Run the two current strict clipping backends. Report both the confined
and exposed lengths, unresolved spans, physical sides, the source of
positive evidence, and any distinct differences in the two route profiles.
If the independent path and received topology disagree, preserve the
reproducer for discussion.

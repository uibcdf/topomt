# Connected access along a supplied route

21 December 2026 · Base `d4054bce` · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)

Use a supplied polyline in the captured strict wet feature. Verify
the full route in the original finite hull, including every segment
and the endpoint ownership. For each requested interval of one
nonzero segment, use the segment direction and both interval endpoints
to define a transverse slab. Evaluate the connected piece containing the
midpoint. Every point along that interval is connected to the midpoint
within the slab by the checked subsegment. Access at this scale includes
turns and motion along the route inside the slab.

Keep original opening IDs and virtual cap contacts on each interval.
The endpoint openings describe the selected route. The same physical
opening may span an end and a side. Preserve the captured opening
identities without inferring geometric roles from their IDs. Keep
optional wall and dry shore measures on their individual spatial
supports. Merge overlaps only when computing lengths along the
polyline for the same observation. A change of slab scale can produce
both access and no access over an overlapping part of the route.
Keep unresolved intervals separate, including any whose midpoint
lies on the hull.

| Control | Declared route intervals and independent reference |
| --- | --- |
| Crossing | Use the axial route from `x=-0.05` to `x=0.05 nm` at `y=z=0`. On its positive half, reuse slabs `[0.039,0.050]` and `[0.030,0.050] nm` from the [checked crossing](connected_section_access_results.md). The first has no hull access and the second reaches two original arms. Verify both wall profiles against the [previous slab comparison](slab_boundary_results.md). |
| Complete lattice | Use the lane `y=z=1/4 nm` from `x=-1/2` to `x=1/2 nm`. Read windows of half-width `5/32, 6/32, 7/32 nm`. Verify the two original route ends and the independently checked `4, 4, 1` clipped pieces with `0, 0, 16` original openings for the selected piece. The no-access length counts the two nested intervals once. |
| Groove | Use the axial line from `x=-0.45` to `x=0.45 nm` at `y=0, z=0.55 nm`. Compare the three 0.30 nm windows against the independently certified upward strip through that range. The central wall matches the original band result. |
| Dense tube | Use consecutive strict legs of the archived [bent route](wall_sections.md), retaining the original endpoints. Check that its central slabs remain in the independently covered hull band before assigning a lateral conclusion. Compare against the complete route's original terminal ownership and retain the visited intervals in arclength order. |

Use both current strict clipping backends on the same captured meshes,
with bounded, low-priority execution. Check invalid route clearance,
duplicate and overlapping intervals, and the exact length bounds before
validating real examples. The qualified result concerns supplied geometry
and interval length. Automatic selection and changes to feature families
retain separate acceptance criteria.

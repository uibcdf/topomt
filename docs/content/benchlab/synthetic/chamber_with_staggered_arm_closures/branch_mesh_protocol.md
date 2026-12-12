# Does the preferred side depend on the mesh?

## Freeze the physical comparison

Use the [original branch selection](branch_attachment_protocol.md) at
137/1024 nm and the open strict DFN at 3/32 nm. Keep the same Python
backend, one worker and strict positive clearance. Compare the original
with all four {download}`single insertions <branch_mesh_v1.json>`.
Each inserts one small sphere below the first span, near either the
inner or the outer end, in either the east or the north arm. Use
both arms on every mesh. A new Delaunay calculation may change the
triangulation even in an arm away from the inserted center.

Require the center to lie inside the original hull. Prove strict
containment with exact squared distances before any graph measurements.
The inserted ball remains inside its host after both radii grow by
the same amount. Therefore the independent validator on the parent
model describes exactly the same free space on every mesh. Reuse a
checked topology per radius. Check the open partition, hull opening
incidence, every wet witness, the five selection anchors and the
assignment of selection witnesses to the same physical components.
Check both fixed launch volumes against the original independent clips.
The first spans are E1 outside the chamber and N1 inside, as determined
by the registered window planes. These labels stay outside the estimator.

## Freeze the comparisons

Use witness containment within each fixed mesh to transfer the selected
regions to the open graph. Use the center and the second span as targets
and the first span as the candidate. Recompute the footprints on each
mesh. Never transfer integer node IDs between meshes. Count crossings
with multiplicity, including seams. Report the footprint size, links
within it, direct contacts with each target and remaining boundary
crossings. A change in these counts demonstrates a local change.
Matching counts alone cannot establish identical graphs.

- Use the [two-target comparison](graph_boundaries_protocol.md).
  Retain both extremes of the free minimum cut. Then constrain the
  entire first footprint to the center and separately to the outer
  target. Prefer the strictly cheaper assignment. Leave a tie open.
  Check the three costs by counting crossing multiplicities for
  admissible partitions on the graph between the targets.
- Repeat the two [starting laws](branch_attachment.md). Keep the same
  first-hit walk and the ocean exit. Require both strict preferences
  to agree before assigning a side. Check the rational solution against
  the sparse solve. Recompute the contribution of each launch node
  from the same fixed box on the new mesh. A repeated selection
  tetrahedron without a unique allocation, overlapping footprints or
  insufficient volume precision leaves the affected estimate unresolved.

A proposal for automatic placement must preserve the correct strict
preference for an arm across the original and all four variants.
Report changes and abstentions separately for each method and arm.
Do not fit a threshold, break a tie using another method or select a
subset of the variants after measuring. A failed graph descriptor with
verified physical connectivity is an experimental result. Stop for review
on disagreement about geometry. Keep public feature registration unchanged.

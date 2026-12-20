# Measure the connector between the two junctions

Keep the published paired junctions and four-arm crossing on the
same atomic lattice and at the same 0.9375 Å probe. Use the original
strict DFND, the frozen graph cuts and both thinning orders. Preserve
the valid and rejected detour widths. Keep the construction points,
named mouth anchors and reference boxes out of the graph prediction.

## Independent sections and volumes

Regenerate the independent power-cell proof for each input and check
its original model, region and opening inventory. Intersect the
physical hull at x = −1.25, 0 and +1.25 Å. Count all free pieces of
each section and record every original opening the pieces meet.
Measure the free area of the entire section with certified bounds.

Keep the reference junction voxels, with half-width 1.25 Å,
from the original construction. The lone voxel in the interior
passage of the paired case defines the connector volume. Its extent
is fixed before scoring. For the crossing, the voxel at the origin
belongs to the single junction. Its center section is a control
for why a connected slice does not itself establish a connector.

## Compare the entire graph cut

Match zones to reference voxels by the names of the complete
terminal openings they retain. Where there is a unique match,
record the construction point incidence and the missed and excess
free volume of each zone. For every valid cut, also compare the
union of the graph zones with the union of reference junction voxels.
This pooled score keeps merged candidates comparable while recording
their loss of a separate junction assignment.

On the paired case partition the free connector voxel into volume
covered by the junction zones, by a residual piece incident to
both junctions, and by all other regions. Quantify the extent of
any predicted connector lying outside that voxel. Check the same
cuts before and after thinning and across valid graph widths.
Evaluate topology and spatial extent together. A cut that absorbs
the connector cannot replace the two-junction interpretation on
this reference even if it covers the reference junction voxels.

Use outward volume intervals with width at most 0.000001 Å³.
Use the same SciPy/Qhull triangulation and replay strict DFND with
both Python and Rust clipping. Execute one process and native
worker at a time with one idle-priority CPU, at most 4 GiB of
address space, 120 CPU seconds and 135 seconds elapsed per stage.

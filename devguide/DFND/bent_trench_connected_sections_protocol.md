# Follow the measured runs through connected sections

This test under [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
and [#179](https://git.uibcdf.org/MolI/topomt/issues/179) follows the
[longitudinal coverage comparison](bent_trench_coverage_protocol.md).
Reuse the original 1.25 Å capture and the runs shared by all three
secant windows. Keep the same centre coordinates, recorded supports,
parent, and aperture.

## Establish a chain from the route

Use the four original coordinate planes as the coarse arrangement. A
part is one connected free region in an arrangement sector. Split each
measured polyline at every plane event with exact rational coordinates.
Check the complete polyline against all atoms. Locate an interior
midpoint of every resulting segment in its original part. For a
transition between parts, identify the connected planar patch crossed
at that precise point and its two incident pieces. The cuts are virtual.
Their blocked status is evidence from the partition and does not
prevent following an original traversable segment.

Include only parts traversed by a positive-length interval connected by
the certified chain. Do not flood over portals that the route never
used. A segment running in a cut plane or an event crossing several
planes at once leaves the corresponding chain unresolved in this test.
Preserve the original straddling, unmeasured and shared volumes.

## Refine the partition and check independent cores

Repeat with one additional transverse plane at the midpoint of the
longitudinal range of each run. Select each new station at the unique
intersection of the measured route with that plane. Both refinements
use the same plane axes and fixed endpoints as the coverage comparison.
Compare the results before choosing a rule for a more general geometry.

For both arrangements recover the whole parent by summing the volumes
of every part. Group the refined parts by the original four plane
signs and verify the archived public volumes in all nine coarse
sectors. Preserve the original opening and its coarse sector
incidence. Cross-check the complete input, wet and dry signatures,
and the registered parent and mouth before and after measuring.

Clip the original, independently cleared prisms at every plane and
locate an interior witness of each subprism. Each subprism is convex
and free, so its witness gives the assignment of its full volume
within its sector. Count how much of each original core the chain
recovers. Measure the projected groove contribution at the far end
of the narrow arm separately. The groove path lies outside that
sector. Its volume should stay outside the groove chain with both
arrangements.

Report the volume attributed to just one chain, to both, or to neither.
These connected pieces are bounds on where each observation could be
used at a specified cutting scale. They can contain room beyond the
measured course and leave a portion of a reference strip outside the
chain. The comparison tests locality and its sensitivity to cuts.
Decisions about the public feature family and separate feature IDs
remain outside the trial.

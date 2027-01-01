# Three blocks with two separate gaps

Arrange three jittered grids with 64 argon sites each along the
x axis. The minimum cross-block center distances are 7.2381 Å on
the left and 7.1130 Å on the right. Both exceed the 6.56 Å sum of
the expanded sphere radii at a 1.4 Å probe.

The two gap landmarks belong to different wet regions. The left
region has 16 wall atoms from the left block and 16 from the
middle. The right region has 16 from the middle and 16 from the
right. Each has one opening. DFND reports two `Pocket` objects
and two `Mouth` objects. The three dry banks are single-participant
banks of 284, 281 and 279 tetrahedra.

Declare the pairs left–middle and middle–right on the same captured
frame. The middle participant belongs to both declared associations.
The gap partition is different from the
[three-block junction](../three_body_junction/index.md), where all
three participants contribute to a single central region.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/three_blocks_interface.pdb>`
and the {download}`reference and observations <reference_v1.json>`.
The [comparison and example](../relief_and_interface_comparison.md)
explain the point query, dry bank and participant evidence.

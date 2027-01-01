# The same gap cut down to two slabs

Keep only the two closest x layers on either side of the
[intermediate gap](../two_blocks_interface/index.md). Both slabs
retain 50 argon sites. The builder preserves the same atomic
coordinates on the retained rows. So the closest pair is again
5.8863 Å apart.

At 1.4 Å the central gap point is blocked, and there is a
`Channel` with 15 openings. Mapping the retained coordinates back
to the full block recovers the same 50 physical wall atoms,
25 on each side.
The local triangulation and the exterior hull change after cropping.
The number of free hull patches rises from 18 to 24.

The 367 dry tetrahedra form two banks, with 188 and 179 cells.
Three cells in the second bank have vertices from both participants.
A carrier may span the participant labels even when its bank has
no pure-core tetrahedron contributed by the other participant.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/two_blocks_interface_slabs.pdb>`
and the {download}`reference and observations <reference_v1.json>`.
The [comparison and example](../relief_and_interface_comparison.md)
explain the point query, dry bank and participant evidence.

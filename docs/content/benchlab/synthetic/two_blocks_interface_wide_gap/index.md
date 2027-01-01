# A wide gap with a free midplane

Widen the builder gap to 6.3 Å. After sampling and rounding, the
closest inter-block pair is 7.1857 Å apart and the gap between the two
x-coordinate bands is 7.148 Å. A 1.4 Å probe requires a distance
greater than 3.28 Å from any argon center. Every point on the
midplane between these bands inside the hull clears both blocks.

At this radius the two banks have 650 and 628 dry tetrahedra.
Each tetrahedron draws its vertices from one participant. The
certified free plane rules out a dry tetrahedron spanning the gap.
The wet space reaches the hull in 28 face patches that join into
**one opening**. `Topography` therefore reports one `Pocket` and
one `Mouth` for this broad solvent gap. Its two walls contain 25
atoms from each participant.

The [intermediate gap](../two_blocks_interface/index.md) has 15
separate openings. Counting openings measures connectivity on
the hull. A gap may remain broadly exposed along a single
connected boundary patch.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/two_blocks_interface_wide_gap.pdb>`
and the {download}`reference and observations <reference_v1.json>`.
The [comparison and example](../relief_and_interface_comparison.md)
explain the point query, dry bank and participant evidence.

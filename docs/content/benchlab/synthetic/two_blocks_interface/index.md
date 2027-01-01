# A wet passage around a dry bridge

Two blocks of 125 argon sites face each other. The nominal gap
is 5 Å and the closest cross-block pair is 5.8863 Å apart.
The two van der Waals spheres at that pair are separate. The
corresponding spheres expanded by the 1.4 Å probe overlap.

The midpoint between the facing x bands at y = z = 0 is blocked.
The full partition finds **one connected wet region** around that
obstruction. Its 18 free hull patches form 15 openings and
`Topography` reports one `Channel` and 15 `Mouth` objects.
The independent partition identifies 25 physical wall atoms from
each block.

The dry graph has a bank of 1,299 tetrahedra, including 22 with
vertices from both blocks. Both original participants can be
declared and read back. Compare the [cropped slabs](../two_blocks_interface_slabs/index.md)
and [wider gap](../two_blocks_interface_wide_gap/index.md) to see
which observations depend on the outside of the structure.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/two_blocks_interface.pdb>`
and the {download}`reference and observations <reference_v1.json>`.
The [comparison and example](../relief_and_interface_comparison.md)
explain the point query, dry bank and participant evidence.

# Two blocks with a fully dry gap

Two jittered grids place 125 argon sites on either side of x = 0.
The nominal builder gap is 2 Å. The closest inter-block pair in the
frozen PDB is 2.8898 Å apart, inside the 3.76 Å sum of the two atomic
radii. Every point of the hull is blocked for a 1.4 Å probe.

DFND records one dry bank with 1,501 tetrahedra. Of those, 241
have vertices from both blocks. `Topography` contains no wet
parent. You can still declare the two original blocks as participants
in one association and recover their exact source indices after
saving and reading the result.

The [intermediate gap](../two_blocks_interface/index.md) also has one
dry bank, with wet passage around the dry bridge.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/two_blocks_fused.pdb>`
and the {download}`reference and observations <reference_v1.json>`.
The [comparison and example](../relief_and_interface_comparison.md)
explain the point query, dry bank and participant evidence.

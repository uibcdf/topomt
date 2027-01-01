# A centered tetrahedral spike

Place three argon sites at the corners of a 2.17 Å radial base and the
fourth at (0, 0, 10) Å. The center hull has volume **20.398 Å³**.
The tip projects to the centroid of the base. This volume describes
the tetrahedral hull of the four centers.

At 1.4 Å the point (0, 0, 5) Å clears all four expanded spheres.
The exact partition has one wet region. The free patches on the
three side faces join into one opening. DFND registers `POC-1`
and one `Mouth`. The probe capacity lies between 3.355535 and
3.355536 Å. At 4.0 Å the tetrahedron is dry and forms a one-cell bank.

Remove the tip and the retained hull is a triangle of area 6.1194 Å².
It has rank two. Directional relief discovery reports
`unsupported_geometry` at both radii, and explicitly evaluating
the tip requires a full-dimensional reference. Compare the
[off-center spike](../tetrahedron_spike_2/index.md) for a change of
shape with the same wet and dry topology.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/tetrahedron_spike.pdb>`
and the {download}`reference and observations <reference_v1.json>`.
The [comparison and example](../relief_and_interface_comparison.md)
explain the point query, dry bank and participant evidence.

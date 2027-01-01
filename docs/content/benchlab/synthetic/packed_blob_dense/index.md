# A dense packing near the limit of fit

A random packing with no deliberately carved cavity can still trap
a probe. The 202 argon sites were sampled in a ball of radius 12 Å
with a minimum center separation of 3 Å. The origin is occupied.
One small space survives elsewhere.

## Check the four walls

The probe center near (−5.33253, −3.39180, −5.32157) Å is free at
1.4 Å. It lies inside a tetrahedron defined by zero-based source atoms
53, 73, 172 and 184. Every triangular face is covered by the expanded
atoms at its corners. A radius below 3.263 Å suffices for this cover,
against the available 3.28 Å. The center is trapped.

| Probe radius (Å) | Independent regions | Public result | Dry tetrahedra |
| ---: | ---: | --- | ---: |
| 1.400 | 1 | One `Void` with a single wet node | 1,004 |
| 1.402 | 0 | No wet feature | 1,005 |

The complete partition places the loss of fit between **1.401859
and 1.401860 Å**. The difference is small enough that the stored
coordinates and the radius convention matter. This precision concerns
the numerical input. It says nothing about how long such a void would
persist in a moving structure.

A size filter can hide a valid single-node result. Use `min_size=0`
to repeat this test. Compare the [looser packing](../pathological_packed_blob_loose/index.md)
at the same initial probe radius.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/packed_blob_dense.pdb>`
and the {download}`reference and DFND observations <reference_v1.json>`.
Use the [shared protocol](../layer_comparison.md) with the probe
radii above. The receipt records the exact witness positions in nm,
the model and proof hashes, the opening assignments and the wet
and dry graph checks.

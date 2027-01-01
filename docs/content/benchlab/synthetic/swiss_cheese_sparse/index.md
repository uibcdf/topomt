# A porous solid with 27 nominal cuts

The builder cuts spheres of radius 4 Å at every combination of −7, 1
and 9 Å along the three axes of a sampled block. The 261 remaining
argon atoms define an irregular convex hull. How many of the 27
centers still describe separate interiors?

## Track each center and each opening

All 27 positions admit a 1.4 Å probe when tested against the individual
atoms. Four lie outside the observation hull. The other 23 give
the following assignment when checked against the whole free space.

| Strict parent | Nominal centers in it | Connected openings | Interpretation |
| --- | ---: | ---: | --- |
| `CHA-1` | 22 | 9 | Many cuts communicate through one region. |
| `VOI-1` | 1 | 0 | The point (1, 1, 1) Å belongs to an enclosed interior. |
| `POC-1` | 0 | 1 | A separate surface pocket contains none of the nominal centers. |

The independent reference locates the four exterior positions at
(1, 9, 9), (9, 1, 9), (9, 9, 1) and (9, 9, 9) Å. Its widest position
in the pocket is near (0.92, 9.15, 5.98) Å. A search restricted to
the cut centers would miss this pocket entirely.

DFND groups 599 local regions into the three parents. Forty free
patches on individual hull faces form ten openings. Each registered
`Mouth` points back to the correct parent. Nine exits from the same
region say how it reaches the exterior. Determining the number of
branches requires further analysis.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/swiss_cheese_sparse.pdb>`
and the {download}`reference and DFND observations <reference_v1.json>`.
Use the [shared protocol](../layer_comparison.md) with the probe
radius above. The receipt records the exact witness positions in nm,
the model and proof hashes, the opening assignments and the wet
and dry graph checks.

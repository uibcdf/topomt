# Three walls, eight enclosed regions

A probe can fit between two closed shells without being able to travel
all the way around the gap. This system tests that distinction twice.

The input has 517 argon sites on three nominal spheres of radii 6, 12
and 18 Å. The builder uses a Fibonacci distribution, target spacing of
3.5 Å and 0.1 Å Gaussian coordinate noise before PDB rounding.
A 1.4 Å probe must keep its center more than 3.28 Å from every site.
The nominal wall separation is 6 Å, slightly less than twice 3.28 Å.
The position of each atom therefore matters.

## Locate the interiors

The two inner boundaries are the convex hulls of the innermost 37
sites and the inner 185 sites together. Every triangle on these hulls
is covered by expanded atoms. The largest radius needed to cover any
of the 70 inner triangles is below 2.586 Å. For the next 292 triangles
it is below 3.087 Å. Neither boundary admits a crossing.

| Where the center can move | Independent regions | Registered at 1.4 Å | Largest probe that fits, approximately (Å) |
| --- | ---: | --- | ---: |
| Inside the first wall | 1 | `VOI-3` | 3.9951 |
| Between the first and second walls | 4 | `VOI-2`, `VOI-6`, `VOI-7`, `VOI-8` | 2.1419 |
| Between the second and outer walls | 3 | `VOI-1`, `VOI-4`, `VOI-5` | 2.1564 |

The origin and points at +9 and +15 Å on the x axis reach three
different voids. The points at −9 and −15 Å are blocked. Enumerating
the entire free set recovers **five additional voids**. Each has a
free center inside four wall atoms whose four triangular faces are
covered. Their limiting probe radii range from about 1.40084 to
1.43115 Å. The [dense packing](../packed_blob_dense/index.md) shows
how little it can take to lose such a region.

DFND joins 2,022 local regions into these eight parents. No parent
has an opening. The innermost one uses 11 atoms to support its wet
tetrahedra. The independent nearest-site cells identify 37 atoms on
its physical wall. Both counts are useful when asking which atoms
line the interior.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/onion_shells_3.pdb>`
and the {download}`reference and DFND observations <reference_v1.json>`.
Use the [shared protocol](../layer_comparison.md) with the probe
radius above. The receipt records the exact witness positions in nm,
the model and proof hashes, the opening assignments and the wet
and dry graph checks.

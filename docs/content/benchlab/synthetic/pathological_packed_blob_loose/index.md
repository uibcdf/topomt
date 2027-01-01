# A channel splits into a pocket and a void

What happens to a channel when the probe grows too large to pass
through it? In this packing, one part still reaches the exterior
and another becomes trapped. The two parts share an ancestor.

The builder samples 104 argon sites in a ball of radius 12 Å with a
minimum separation of 3.8 Å. The [denser sample](../packed_blob_dense/index.md)
uses the same seed and a different rejection criterion. The two
point sets differ. Only changes of probe radius within one frozen
sample keep the obstacle geometry fixed.

| Probe radius (Å) | Voids | Pockets | Channels | Physical openings |
| ---: | ---: | ---: | ---: | ---: |
| 1.4 | 14 | 13 | 4 | 29 |
| 2.0 | 2 | 2 | 0 | 2 |

## Follow positions instead of matching labels

At 2 Å every free position was also free at 1.4 Å. Every connected
path at 2 Å was possible at the smaller radius. A single point from
each later region therefore identifies its unique earlier owner.

| Earlier parent at 1.4 Å | Earlier openings | Descendants at 2 Å |
| --- | ---: | --- |
| `CHA-1` | 9 | `VOI-2` and `POC-2` |
| `CHA-2` | 3 | `VOI-1` |
| `POC-1` | 1 | `POC-1` |

The other 28 regions lose fit entirely. Both the independent cell
partition and the public point queries recover these four links.
One child of `CHA-1` reaches its greatest clearance on the hull.
The other has no route to the hull. The identical pocket labels
in the third row are incidental. The common position supplies the
evidence of continuity.

The point (−1, 3, 2) Å belongs to `CHA-1` at 1.4 Å but is blocked
at 2 Å. Tracking that position alone would miss both descendants.
[Run the four-position example](../layer_comparison.md#follow-the-split)
using the two downloads below.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/pathological_packed_blob_loose.pdb>`
and the {download}`reference and DFND observations <reference_v1.json>`.
Use the [shared protocol](../layer_comparison.md) with the probe
radii above. The receipt records the exact witness positions in nm,
the model and proof hashes, the opening assignments and the wet
and dry graph checks.

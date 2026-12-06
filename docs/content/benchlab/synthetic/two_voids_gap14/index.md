# Two hollow spheres across a gap

Can the same observation hull retain two enclosed cavities and an accessible space between them? The frozen input has 132 argon centers on two nominally 8 Å radius shells, separated by a 14 Å gap between their nominal surfaces.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/two_voids_gap14.pdb>`.

The independent check locates both shell centers, the midpoint of the gap and the hull point along the positive-y ray from that midpoint. It checks the segments between these positions and enumerates the full region and opening partition.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 3 | 1 | 2 `Void`, 1 `Pocket`, 1 `Mouth` |
| 2.2 | 3 | 1 | 2 `Void`, 1 `Pocket`, 1 `Mouth` |

At both probe radii, each shell center lies in its own enclosed region. The center of the gap belongs to a third region and has a clear segment to that region's sole hull opening. The blocked segments from the gap toward both shell centers agree with the independent separation of the three regions.

The [system notebook](system.ipynb) shows the reference geometry. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

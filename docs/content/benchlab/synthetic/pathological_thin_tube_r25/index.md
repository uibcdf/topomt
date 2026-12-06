# Very narrow tube

Can a probe cross a bore near its steric limit? The frozen 30-argon input samples a tube of nominal radius 2.5 Å and length 16 Å. The study tracks openings at the two ends and on the lateral hull.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_thin_tube_r25.pdb>`.

The reference tests the straight axis between its two hull intersections. Its limiting probe radius is the smallest distance from that segment to any atomic center, minus the common atomic radius. The whole-hull power-cell certificate also follows any off-axis connections.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 0.4 | 1 | 3 | 1 `Channel`, 3 `Mouth` |
| 0.5 | 1 | 2 | 1 `Channel`, 2 `Mouth` |
| 0.7 | 5 | 0 | 5 `Void` |
| 1.4 | 0 | 0 | Empty |

The straight axis clears the 0.4 Å probe and closes at a radius of about 0.470618 Å. At 0.4 Å the same free region touches both ends and one lateral opening.

At 0.5 Å the straight axis is blocked. One connected region still reaches both end openings and an 18-segment checked detour connects their representatives. At 0.7 Å every remaining region is enclosed. The center hull is fully excluded at 1.4 Å.

The [system notebook](system.ipynb) shows the exact reference observations. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

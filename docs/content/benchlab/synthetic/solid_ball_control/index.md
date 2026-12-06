# Solid ball control

Does a sampled solid retain any space for a spherical probe? The frozen input has 56 argon centers sampled from a filled ball of nominal radius 8 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/solid_ball_control.pdb>`.

We check the complete center hull at 1.4 Å and at the smaller radius of 1.0 Å. The named positions sample the origin, three neighboring interstices and an intersection of the vertical axis with the hull.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1 | 27 | 1 | 26 `Void`, 1 `Pocket`, 1 `Mouth` |
| 1.4 | 0 | 0 | Empty |

At 1.0 Å the reference detects 26 enclosed regions and one region with an opening. The center sample is blocked and the three adjacent sampled interstices belong to separate enclosed regions. At 1.4 Å the entire hull is excluded.

The [system notebook](system.ipynb) shows the reference geometry. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

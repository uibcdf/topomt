# Flattened cavity

Does carving a thin disk from a grid leave one connected space for the probe? This input is a frozen block of 183 argon atoms with radius 1.88 Å. Its nominal cut has a radius of 7 Å and a half-thickness of 2 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_oblate_void.pdb>`.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 2 | 0 | 2 `Void` |
| 2.2 | 0 | 0 | Empty |

At 1.4 Å the exact model contains two enclosed regions. The nominal disk center and the four sampled axial points are obstructed. The checked partition establishes that the two regions are physically separate inside the complete center hull.

At 2.2 Å expanded atom balls cover the entire hull. DFND retains all 1,063 full-dimensional dry tetrahedra for analysis of the solid side.

Each void can hold the smaller probe at its own centroid. Their
volume-weighted mean is blocked. [Compare the two centroids with the
island case](../void_with_island/shape.md).

The [system notebook](system.ipynb) shows the reference geometry. The [DFND notebook](dfnd.ipynb) checks native and public receiving for both backends.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

# Shallow blind well

Does a shallow drilled well remain connected as the probe grows? The frozen lattice contains 135 argon atoms and a nominal cylindrical cut 6 Å in radius and depth.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/blind_well_d6_r6.pdb>`.

The independent check identifies the upper hull point and samples the well axis at heights 6.4, 5.5 and 4.0 Å. Path segments start at those axial heights. The full partition counts any nearby pockets beyond the named points.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 1 | 1 | 1 `Pocket`, 1 `Mouth` |
| 2.2 | 2 | 2 | 2 `Pocket`, 2 `Mouth` |

At 1.4 Å the upper opening reaches the axial point at 6.4 Å. The 5.5 and 4.0 Å samples are blocked. The reference finds one region and one opening on the full hull.

At 2.2 Å the axial point on the upper hull remains in a free region and all three lower axial samples are covered. The complete partition finds two separate regions, each with one opening.

The [escape study](escape.md) follows two fixed interior positions
through the split. It also checks whether the well can trap a probe at
any radius from 1.4 Å upwards. [Plot the limits](inspect_escape.ipynb).

The [shape study](../surface_groove/opening_shape.md) measures both
remnants separately. The larger one has a centroid where the probe
cannot fit. Its wall can be traced to individual atoms.

The [system notebook](system.ipynb) shows the exact reference observations. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
escape
```

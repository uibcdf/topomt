# Asymmetric dumbbell

Do unequal chambers stay connected as a probe grows? The frozen input contains 86 argon atoms sampled from overlapping shells of radii 8 and 5 Å. The sphere centers are 11 Å apart.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/asymmetric_dumbbell.pdb>`.

The study locates the two nominal chamber centers and the axis point on the intersection plane of the construction spheres, at x ≈ 1.77 Å. It checks the direct axial segments and queries the whole-hull reference for a path between the chamber centers.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 1 | 0 | 1 `Void` |
| 2.2 | 2 | 0 | 2 `Void` |

At 1.4 Å the sampled axis point in the throat plane is blocked. A ten-segment, all-atom certificate establishes a detour between the chamber centers in one enclosed region.

At 2.2 Å both centers still accommodate the probe. Their membership in two independently certified regions proves separation.

The same two centers give `connected` at 1.4 Å and `separate` at
2.2 Å with `Topography.get_point_passage()`. At the larger radius
each center belongs to a different `Void`. In the
[toroidal control](../toroidal_void/circuit.md#can-the-same-two-points-still-communicate)
the points keep a detour inside one void after the direct path closes.

The [system notebook](system.ipynb) shows the independent geometry. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

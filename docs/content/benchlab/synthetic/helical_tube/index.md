# Helical tube

Can the probe connect the ends of a tube that makes one and a half turns? The frozen PDB has 384 argon atoms around a nominal helix of radius 8 Å, pitch 10 Å and tube radius 4.5 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/helical_tube.pdb>`.

The exact reference follows both end points on the center hull, the polygonal spine between them, the direct end chord and three chords between matching points one turn apart. It checks the hull partition and the support planes of all openings. The larger hull and atom inventory use a local work budget.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 1 | 2 | 1 `Channel`, 2 `Mouth` |
| 2.2 | 3 | 3 | 1 `Void`, 1 `Pocket`, 1 `Channel`, 3 `Mouth` |

At 1.4 Å all 24 segments of the nominal spine between the tested hull points are clear. The reference also certifies a 35.02 Å route between the same endpoints. The nominal path is 81.93 Å long. The shorter route includes a vertex 8.21 Å from the nominal polyline and stays in the full center hull.

At 2.2 Å nine segments of the nominal spine are blocked. An 87.93 Å route still connects both ends. The smaller-probe upper opening divides into two. One remains attached to the channel, and the other belongs to a separate pocket. The reference also finds an enclosed void.

All three direct chords between turns are blocked at both radii. At 1.4 Å the search finds certified paths with zero net projected winding between those stations. Their lengths range from 61.74 to 62.32 Å, compared with 50.93 Å along the nominal turn. Every hull opening found at either probe has a supporting plane incident to a terminal ring.

The [route study](routes.md) compares an interior shortcut with a
widest passage between the same two points. Follow both curves in
the [clearance notebook](inspect_routes.ipynb).

The [system notebook](system.ipynb) shows the reference geometry. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
routes
```

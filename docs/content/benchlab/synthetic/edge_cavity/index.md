# Corner cavity

Can a single opening extend across adjacent faces of a convex hull? This
catalog input cuts out a corner of a 208-atom argon block. The atom radius
is 1.88 Å. The two profiles share the exact hull of the same centers.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_edge_cavity.pdb>`.

| Probe (Å) | Free regions | Hull openings | Hull faces met by the opening | Public DFND |
| ---: | ---: | ---: | ---: | --- |
| 1.1 | 1 | 1 | 3 | One `Pocket` and one `Mouth` |
| 1.4 | 1 | 1 | 1 | One `Pocket` and one `Mouth` |

At 1.1 Å the verifier certifies a path along the hull from a point in the
original face to the shared edge. It checks every segment against all atoms.
The complete reference places the face patches on three different hull
planes in the same opening. DFND makes them supports of one `Mouth` on the
same `Pocket`. The larger probe keeps one opening within a single plane.
Together with the [open U-shaped channel](../open_u_channel/index.md), this
case checks how mouth identity follows connectivity on the hull boundary.

The [course recovery comparison](../curved_groove/recovered_bends.md#one-oblique-mouth-and-one-mouth-across-a-corner)
uses both cuts to check the limits of an observer that requires a
rectangular Cartesian opening plane.
The [local frame and fold study](folded_frames.md) measures free
areas on the oblique planes and verifies routes between the patches.

The [system notebook](system.ipynb) shows the supporting triangles and the
checked path. The [DFND notebook](dfnd.ipynb) verifies both cases in Python
and Rust. {download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
folded_frames
```

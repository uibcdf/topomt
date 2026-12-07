# Tapered tube

How far can a probe travel from the wide entrance of a progressively narrower
tube? The frozen catalog geometry has 48 argon atoms with radius 1.88 Å.
Its nominal rings taper from a radius of 6 Å near $z=0$ to 1.5 Å near
$z=16$ Å. The narrow axial endpoint is blocked at all three studied probe
radii. The reference uses the coordinates and radii received from the original
{download}`PDB <../../../../../topomt/data/synthetic/pathological_conical_channel.pdb>`.

| Probe (Å) | Free regions | Hull openings | Furthest tested point reached on the axis | Public DFND |
| ---: | ---: | ---: | ---: | --- |
| 0.6 | 2 | 1 | $z=10$ Å | One `Pocket` and one `Void` |
| 1.4 | 2 | 1 | $z=8$ Å | One `Pocket` and one `Void` |
| 2.4 | 1 | 1 | $z=4$ Å | One `Pocket` |

For each probe the checker reconstructs the complete power-cell partition
of the center hull. It verifies each straight segment from the wide entrance
using all atoms. At 0.6 Å the point $z=14$ Å is also free and belongs to a
separate void. The point $z=12$ Å is blocked and the exact partition certifies
the separation across all possible paths in the hull. At 2.4 Å the
enclosed region is gone. The sampled points in the table provide lower
bounds on straight axial reach from the wide entrance.

Following the wide entrance from 1.4 to 0.6 Å selects its own finite
region at each radius. At 0.6 Å the center at 14 Å still belongs to the
separate enclosed region. It contributes to habitable space and stays
outside the measured entrance's gain. The [shell volume study](../shell_with_opening/access_volumes.ipynb)
shows how to count these two kinds of support separately.

The [system notebook](system.ipynb) shows the axial section and the checked
segments. The [DFND notebook](dfnd.ipynb) checks the native results and verifies
the ownership of the wide `Mouth` in the public `Topography`. The native
region and opening partitions agree with the exact reference in Python and
Rust. {download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

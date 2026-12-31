# When does a spherical wall seal?

A probe can fit inside a chamber long after the last exit has closed.
The five shells below let us change the sampling of the wall and the
number of deliberately removed caps. The question in each case is
whether a continuous path for the **probe center** reaches the surface
of the convex hull of the atomic centers.

| Shell | Sites | Openings at 1.4 Å | Last exit closes (Å) | Last center disappears (Å) |
| --- | ---: | ---: | ---: | ---: |
| [Dense](hollow_sphere_void/index.md) | 103 | 0 | 0.912572–0.912573 | 7.942012–7.942013 |
| [One cap](hollow_sphere_pocket/index.md) | 96 | 1 | 3.576222–3.576223 | 7.916400–7.916401 |
| [Larger, porous](hollow_sphere_leaky/index.md) | 89 | 4 | 1.671142–1.671143 | 9.949294–9.949295 |
| [Sparse](pathological_undersampled_sphere/index.md) | 59 | 3 | 1.726640–1.726641 | 7.985606–7.985607 |
| [Two caps](two_openings_open/index.md) | 89 | 2 | 4.156217–4.156218 | 7.901360–7.901361 |

The last two columns bound **probe radii** for the frozen numerical
inputs. The precision describes the calculation on those coordinates.
The rounded PDBs describe synthetic structures. A change in the sampled
wall can shift the thresholds substantially.

## How the reference works

All sites have the same 1.88 Å atomic radius. The independent validator
divides the hull into convex cells, one per nearest site. The cells
stay fixed as the probe grows. Within each cell a point is free when
its distance to its owner exceeds the sum of the two radii. Touching
the expanded atom blocks passage.

The maximum distance to a fixed site in a convex polytope occurs at
a vertex. Apply this first to the parts of the cells on the hull and
then on the full cells to find the two limits. To count exits, the
validator also checks the closest approach along every edge. It groups
the surviving vertices and clear edges on the hull separately from
the full diagram. Each of the sampled occupied interiors is connected.
The number of openings can rise when an opening splits, even though
the set of free points can only shrink.

DFND uses a different decomposition. It builds the wet graph from
local free regions in Delaunay tetrahedra. We check the grouping
of the free hull patches and ask which mouth contains an exact
reference point from each opening. Looking up the same point at the
preceding radius identifies the earlier opening. Use this geometric
correspondence when comparing queries because feature IDs belong
to a particular result.

## Repeat the point query

Download the [two-cap input](two_openings_open/index.md) into the
working directory. The example reads the registered feature at the
origin and counts the physical openings of its component.

```python
import topomt as tpm
from topomt import pyunitwizard as puw

topo = tpm.get_topography(
    'two_openings_open.pdb',
    method='dfnd',
    probe_radius=puw.quantity(1.4, 'angstroms'),
    connectivity_policy='shared_faces',
    min_size=0,
    workers=1,
)
origin = puw.quantity([0, 0, 0], 'nm')
profile = topo.get_probe_access_profile(
    origin, probe_radii=puw.quantity([1.4, 3.0, 4.2, 8.0], 'angstroms')
)
for sample in profile['samples']:
    print(sample['access'], sample['feature_type'], len(sample['openings'] or {}))
```

```text
open channel 2
open pocket 1
enclosed void 0
excluded None 0
```

On this shell the center remains a useful marker until after both
closures. In general, losing fit at one chosen position leaves open
the possibility of a displaced free region. The final column above
uses the whole hull to resolve that question.

The linked studies compare the independent reference and strict DFND
on 26 captures in all. The counts describe the topology of a spherical
probe. They do not establish a tube axis, binding affinity or the
accessibility of a flexible ligand.

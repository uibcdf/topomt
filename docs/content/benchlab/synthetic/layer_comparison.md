# Which interiors belong together?

An indentation drawn into a block can communicate with many other cuts.
A space between two walls can break into several isolated interiors.
To see which occurred, follow the center of a spherical probe through
the frozen atomic coordinates.

| Input | Sites | Free regions at 1.4 Å | Openings | Question |
| --- | ---: | ---: | ---: | --- |
| [Three concentric walls](onion_shells_3/index.md) | 517 | 8 | 0 | Can the probe move around an entire gap? |
| [Five-arm cut](pathological_star_void/index.md) | 500 | 4 | 0 | Where is the interior when its nominal center is blocked? |
| [Thin partition](two_chambers_septum/index.md) | 313 | 2 | 0 | Could the probe pass around the midpoint? |
| [Porous block](swiss_cheese_sparse/index.md) | 261 | 3 | 10 | Which cuts share the same way out? |
| [Dense packing](packed_blob_dense/index.md) | 202 | 1 | 0 | Can a single wet node be a real void? |
| [Loose packing](pathological_packed_blob_loose/index.md) | 104 | 31 | 29 | What survives when the probe grows? |

## How to read the results

Each argon atom has radius 1.88 Å. At 1.4 Å the center must remain
more than 3.28 Å from every atom. We restrict it to the closed convex
hull of the atomic centers. A free region reaches the exterior through
a connected free patch on that hull. A path through the exterior
does not join two interiors. The examples use **all** wet regions,
including those carried by a single tetrahedron.

The independent reference constructs a convex nearest-site cell for
each atom. It checks the exact vertices, whole free edges and their
connections, first in the full hull and then on its surface.
A point of maximum clearance identifies each region and each opening.
DFND uses connected passages between free parts of Delaunay tetrahedra.
We ask which topographic feature owns each reference point, which faces
belong to its openings and which mouths return to the same parent.

In this panel, each closed region is a `Void`, each one-opening region
a `Pocket` and each region with several openings a `Channel`. This
describes the connectivity reported for these inputs. Shape, branch
count and suitability for binding need further evidence.
[Compare the spherical walls](shell_comparison.md) for another
example of how exits change with probe size.

## Follow the split

Save the PDB and JSON from the [loose packing](pathological_packed_blob_loose/index.md)
in the working directory. Use the recorded coordinates as fractions.
One witness lies exactly on a boundary where rounding can change
the answer.

```python
import json
from fractions import Fraction
from pathlib import Path

import topomt as tpm
from topomt import pyunitwizard as puw

study = json.loads(Path('reference_v1.json').read_text())
assert study['case'] == 'pathological_packed_blob_loose'
captures = [
    tpm.get_topography(
        study['case'] + '.pdb',
        method='dfnd',
        probe_radius=puw.quantity(radius, 'angstroms'),
        connectivity_policy='shared_faces',
        min_size=0,
        workers=1,
    )
    for radius in (1.4, 2.0)
]
for region in study['cuts'][1]['regions']:
    position = puw.quantity(list(map(Fraction, region['witness_nm'])), 'nm')
    ids = []
    for topo in captures:
        profile = topo.get_probe_access_profile(position)
        ids.append(profile['samples'][0]['feature_id'])
    print(*ids)
```

```text
CHA-1 VOI-2
POC-1 POC-1
CHA-1 POC-2
CHA-2 VOI-1
```

Read each line from the smaller probe to the larger one. The first
and third rows share an earlier owner. At 2 Å one descendant is
enclosed and the other retains one exit. Feature IDs are local to
each result. The exact positions establish the relationship.

These checks use the stored PDBs and the numerical inputs received
by DFND. The last digits of a computed threshold describe this model.
They do not measure the uncertainty of a biological structure.

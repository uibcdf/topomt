# Probe access, dry banks and molecular participants

At the same probe radius, a dry bridge can connect two blocks while
an accessible region passes around it. The probe may reach walls
from both blocks. Their atom membership stays available for declaring
an interface association regardless of the number of dry banks.

| Frozen system | Wet parents at 1.4 Å | Physical openings | Dry banks |
| --- | --- | ---: | ---: |
| [Centered spike](tetrahedron_spike/index.md) | 1 pocket | 1 | 0 |
| [Off-center spike](tetrahedron_spike_2/index.md) | 1 pocket | 1 | 0 |
| [Fused blocks](two_blocks_fused/index.md) | None | 0 | 1 |
| [Intermediate gap](two_blocks_interface/index.md) | 1 channel | 15 | 1 |
| [Cropped slabs](two_blocks_interface_slabs/index.md) | 1 channel | 15 | 2 |
| [Wide gap](two_blocks_interface_wide_gap/index.md) | 1 pocket | 1 | 2 |
| [Three blocks in a row](three_blocks_interface/index.md) | 2 pockets | 2 | 3 |
| [Buried interface cavity](interface_pocket/index.md) | 1 void | 0 | 1 |
| [Open interface cavity](interface_pocket_open/index.md) | 1 pocket | 1 | 1 |

## Read the geometry at three levels

**Access.** The independent reference partitions the hull by nearest
argon site and checks the entire free topology with rational arithmetic.
Each region and opening has its own witness. DFND connects the free
pieces in the Delaunay tetrahedra. Its registered wet families here
follow the incidence of each region with the exterior. The wide gap
shows how a broad exposed region can have a single connected opening.

**Dry banks.** Two dry tetrahedra that share a face belong to the
same bank. A path of five dry cells joins the two cores in the
intermediate gap. An independent obstruction check covers the
whole of each cell. The farther gap has a uniformly free midplane
that excludes any equivalent dry bridge.

**Participants.** The left and right groups come from the frozen
builder geometry. They can each contribute to the physical wall of a
wet feature in the same dry bank. A declaration stores which original
atoms belong to each participant. A registered `Interface` with a
spatial extent requires additional geometry, such as a qualified
[projected patch](local_polygonal_interface/index.md). The older
bank-based interface flag belongs to the separate legacy calculation.

## Read the cavity and declare the participants

Save the two downloads from the [buried cavity](interface_pocket/index.md)
in the working directory. Query the origin, then declare the two
participant selections in the captured frame.

```python
import json
from pathlib import Path

import topomt as tpm
from topomt import pyunitwizard as puw

study = json.loads(Path('reference_v1.json').read_text())
topo = tpm.get_topography(
    study['case'] + '.pdb',
    method='dfnd',
    probe_radius=puw.quantity(1.4, 'angstroms'),
    connectivity_policy='shared_faces',
    min_size=0,
    workers=1,
)
sample, = topo.get_probe_access_profile(puw.quantity([0, 0, 0], 'nm'))['samples']
left, right = [f'atom_index in {group}' for group in study['groups']]
key = topo.declare_interface(left, right)
participants = topo.get_interface_association(key).participants
print(sample['feature_id'], sample['access'])
print([len(p.atom_indices) for p in participants])
```

```text
VOI-1 enclosed
[200, 200]
```

Use the [open variant](interface_pocket_open/index.md) to recover
`POC-1`, open access and two participants of 198 atoms each. These
queries report geometry at the given input radii. A biochemical
binding site requires further evidence.

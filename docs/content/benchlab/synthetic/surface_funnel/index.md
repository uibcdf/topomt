# A funnel with small widenings

Does a probe entering a conical depression find a steadily narrowing
passage? A 1.4 Å sphere can descend **7.12 Å** along the central line.
A small widening breaks the monotonic taper even though the first
three cuts all suggest one.

The {download}`input <../../../../../topomt/data/synthetic/surface_funnel.pdb>`
contains 557 argon sites of radius 1.88 Å. The construction removes
sites inside a cone that narrows from 8 to 2.5 Å in radius over
10 Å. The retained sites lie 2.6 Å apart. The upper plane of the
actual center hull is at z = 10.4 Å.

## Follow the probe

Start at x = y = 0 on that plane and move down. At each depth, move
sideways until the first contact on each side. Each width measures
how far the **center** can move between the two limits. The 1.4 Å
probe has already been accounted for.

| Depth from the hull (Å) | Width along x (Å) | Width along y (Å) |
| ---: | ---: | ---: |
| 1.7800 | 6.75254 | 6.75254 |
| 3.5600 | 4.71887 | 4.71887 |
| 5.3400 | 3.84598 | 3.84598 |
| 5.5625 | 3.88019 | 3.88019 |

At the third station the centers of the two limiting atoms along x
are slightly above the probe. The gap widens as the probe passes
below them. The last station confirms the change with a width
increase of 0.03421 Å. Equality along x and y leaves other directions
untested. [Compare a deeper cone and a long groove](../surface_cleft/index.md).

## Can a larger sphere get stuck?

For this fixed set of atoms, every region that still fits a probe of
radius at least 1.4 Å has access to the exterior. An enclosed region
would need an interior maximum of clearance. Subdivision excluded
all but 32 small boxes. Checking the possible nearest sites in those
boxes ruled out the remaining maxima. The same conclusion holds for
the decimal PDB and the coordinates received by DFND.

At 1.4 Å, DFND finds 25 local regions in one connected component.
The public result is one `Pocket` with one `Mouth`. Here the family
describes the one-opening topology. The experiment above answers the
separate question of geometric trapping.

## Which atoms actually limit motion?

The 19 atoms supporting the pocket's tetrahedra all contribute to
the wall. Fourteen more wall atoms lie outside that support, including
atom 278 at the bottom of the measured path. All 33 are contactable.
Indices follow the downloaded PDB in zero-based order.

Run the example beside the downloaded file.

```python
import topomt as tpm

q = tpm.pyunitwizard.quantity
topo = tpm.get_topography(
    'surface_funnel.pdb', method='dfnd', probe_radius=q(1.4, 'angstroms'),
    connectivity_policy='shared_faces', min_size=0, workers=1,
)
(sample,) = topo.get_probe_access_profile(q([0, 0, 6.84], 'angstroms'))['samples']
roles = topo.get_feature_atom_contacts(sample['feature_id'])
print(sample['access'], sample['feature_id'], len(sample['openings']))
print(278 in roles['support_atom_indices'], 278 in roles['wall_atom_indices'])
```

```text
open POC-1 1
False True
```

The {download}`measurement record <reference_v1.json>` preserves both
numerical models, the contacts, the wet and dry graph identifiers
and the path through the saved result. The clearance proof establishes
escape. It leaves the global count of regions and their volume to
separate validation.

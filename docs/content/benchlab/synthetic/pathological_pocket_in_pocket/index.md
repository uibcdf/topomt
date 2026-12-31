# Can a probe enter a well inside a bowl?

A smaller depression is visible in the construction. Before naming
a subpocket, ask two questions. Can a sphere reach the lower space?
If it can, where does that space begin?

The {download}`442-site input <../../../../../topomt/data/synthetic/pathological_pocket_in_pocket.pdb>`
was cut in two steps, a bowl of radius 8 Å above z = 10 Å and a
well of radius 3 Å above z = 4 Å. The sites were then displaced.
We use the stored coordinates, an atomic radius of 1.88 Å and
the convex hull of the centers. The nominal floor plane is a
reference for measurement.

## A 1.4 Å probe stays above the floor

On the central line the upper hull is at z ≈ 15.17710 Å. The center
can move down 4.73442 Å before meeting the sphere around atom 265
in zero-based order. A blocked centerline might still allow a
side entrance. To check that possibility, subdivide the **entire**
bounding box below and including z = 10 Å until an expanded atom
covers every point of each remaining box. All 4,390 final boxes
pass in both numerical representations. A probe this large cannot
occupy the lower well anywhere.

At this radius DFND finds 64 local regions, one `Pocket` and one
`Mouth`. Of 37 supporting atoms, six do not contribute to the wall.
Another 21 contribute from outside the support. All 52 wall atoms
are contactable. The {download}`base study <reference_v1.json>`
also checks that every surviving region can reach the exterior as
the probe radius increases.

## A 0.8 Å probe reaches the lower well

The entire central segment down to z = 6 Å clears every expanded
atom. DFND reports 107 local regions and the same family counts.
Try two horizontal cuts on this smaller probe's result.

```python
from fractions import Fraction

import topomt as tpm

q = tpm.pyunitwizard.quantity
topo = tpm.get_topography(
    'pathological_pocket_in_pocket.pdb', method='dfnd',
    probe_radius=q(0.8, 'angstroms'), connectivity_policy='shared_faces',
    min_size=0, workers=1,
)
(sample,) = topo.get_probe_access_profile(q([0, 0, Fraction(3, 5)], 'nm'))['samples']
print(sample['access'], sample['feature_id'])
for z in (Fraction(1), Fraction(9, 10)):
    cut = topo.get_feature_section_partition(
        sample['feature_id'], q([0, 0, z], 'nm'), (0, 0, 1)
    )
    print(cut['status'], len(cut['portals']), len(cut['parts']))
```

```text
open POC-1
separating 1 2
separating 1 2
```

At **both** 10 and 9 Å the upper part owns the sole exterior
opening. The lower part has no other way out. Yet the cuts place
a cube of side 0.2 Å centered at (0, 0, 9.5) Å on opposite sides.
The cube lies inside the hull, avoids every expanded sphere and
meets the free central path. The candidate lower volumes therefore
differ by **at least 0.008 Å³**. This is a lower bound from one
small witness. The total difference can be larger.

The {download}`two cuts and clearance proof <smaller_probe_v1.json>`
show why the lower space is identifiable while its boundary is
ambiguous. The result keeps the measurements on the parent. The
historical catalogue count used a different connectivity policy
and a size filter. Here all sites come from the PDB and the strict
query retains every region.

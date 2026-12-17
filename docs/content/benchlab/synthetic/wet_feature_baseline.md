# Can two pockets share all their support atoms?

Yes. In [Separated gates](separated_gates/index.md) a 1.4 Å probe can
enter the middle tetrahedron from either side. It cannot pass between
the two sides anywhere inside the hull. Strict DFND finds two pockets.
Each has the **same six support atoms** and **its own opening**.
An atom selection alone cannot tell you which pocket you are studying.

## Follow each opening to its owner

Start with the packaged six-carbon PDB. Look up each pocket by feature
ID and inspect the regions and openings in its depth profile.

```python
import topomt as tpm

pdb = tpm.systems['separated_gates']['separated_gates.pdb']
topo = tpm.get_topography(
    str(pdb),
    method='dfnd',
    probe_radius=tpm.pyunitwizard.quantity(1.4, 'angstroms'),
    connectivity_policy='shared_faces',
    dry_adjacency='positive_area',
)
for pocket in topo.get_features(by='type', value='pocket'):
    depth = topo.get_feature_depth_profile(pocket.feature_id)
    (opening,) = depth['openings'].values()
    print(pocket.feature_id, sorted(depth['regions']), opening['mouth_id'])
```

| Pocket | Local regions in this result | Registered mouth |
| --- | --- | --- |
| `POC-1` | 1, 3, 5 | `MOU-1` |
| `POC-2` | 0, 2, 4 | `MOU-2` |

These IDs belong to one calculation. The support atoms identify the
tetrahedra that hold the regions. Determining which atoms the probe can
touch from each side requires a separate contact calculation.

## What changes with probe radius?

For these five runs the independent geometric reference counts connected
regions for the **probe center** inside the convex hull of the atom
centers. A physical opening is a connected free part of the hull.
The last two columns show what the public registry returns for the
explicit policies above.

| System | Probe (Å) | Free regions | Openings per region | Registered parent features | `Mouth` children |
| --- | ---: | ---: | --- | --- | ---: |
| [Regular tetrahedron](regular_tetrahedron/index.md) | 1.2 | 1 | 4 | 1 `Percolating` | 0 |
| Regular tetrahedron | 1.4 | 1 | 0 | 1 `Void` | 0 |
| Regular tetrahedron | 1.7 | 0 | No region | None | 0 |
| Separated gates | 1.0 | 1 | 1 | 1 `Percolating` | 0 |
| Separated gates | 1.4 | 2 | 1 each | 2 `Pocket` | 2 |

The tetrahedron has zero mouth children at every radius. At 1.2 Å the
depth profile recovers four physical openings and a depth of zero.
At 1.4 Å the surviving region is enclosed, so depth to the exterior is
undefined. At 1.7 Å no center fits. The distinction matters whenever
you use the number of mouths to reason about access.

## What the comparison establishes

The reference and DFND used the same coordinates, atomic radii and
probe in each calculation. These are the packaged PDBs, including the
rounding of the tetrahedron. We checked the ownership of individual
free positions and hull patches, then compared the public records with
DFND. Python and Rust agreed on all five profiles. The checks establish
connectivity and transfer of the reported assignments for these inputs.
They leave the interpretation of shape, wall area and volume open.

{download}`Download the five observations and reference identities <artifacts/wet_feature_baseline_v1.json>`
or explore the [window and wall controls](public_projection_audit.md).

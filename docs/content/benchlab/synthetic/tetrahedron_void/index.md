# Four argon atoms at a wider spacing

Does the same probe that fits inside the [smaller carbon tetrahedron](../regular_tetrahedron/index.md) also pass through this tetrahedron’s faces? The file name records the original construction idea. The answer depends on the probe radius.

{download}`Frozen argon PDB <../../../../../topomt/data/synthetic/tetrahedron_void.pdb>`.

## Predict the three transitions

The four argon centers are the even-minus sign combinations of
$(a,a,a)$ with $a=2.121$ Å. Each atom has radius 1.88 Å. A probe of
radius $r$ requires a distance **greater** than $1.88+r$ from each center.
The largest squared distances to the nearest center on an edge, on a
face and in the solid tetrahedron are respectively $2a^2$, $8a^2/3$
and $3a^2$. The corresponding maximizers are the edge midpoint, the
face centroid and the center of the tetrahedron.

One can check connectivity directly. For a point $x$ in this tetrahedron,
the squared distance to the nearest vertex at $t x$ is

$$
3a^2 + t^2 |x|^2 - 2t\max_i(x\cdot v_i).
$$

Since $x$ is a convex combination of the vertices $v_i$, the maximum
is at least $|x|^2$. Moving toward the center from $t=1$ to $t=0$ can
only increase clearance. The same argument about a face centroid
holds within the face, where the opposite vertex is farther away.
Once the edges are blocked each free face therefore contributes one
separate opening. Every free point inside still has a path to the center.

## Compare with Topography

| Probe (Å) | Free regions | Hull openings | Public features |
| ---: | ---: | ---: | --- |
| 1.40 | 1 | 4 | One `Percolating` |
| 1.65 | 1 | 0 | One `Void` |
| 1.85 | 0 | 0 | Empty |

At 1.40 Å the four disconnected openings belong to the same exposed
component. The depth profile reports four exits. A `Percolating`
feature has no registered `Mouth` children. Counting only those
children would miss every exit in this example.

Run this with the downloaded file in the working directory.

```python
import topomt as tpm

for radius in (1.4, 1.65, 1.85):
    topo = tpm.get_topography(
        'tetrahedron_void.pdb', method='dfnd',
        probe_radius=tpm.pyunitwizard.quantity(radius, 'angstroms'),
        connectivity_policy='shared_faces', min_size=0, workers=1,
    )
    for feature in topo.values():
        profile = topo.get_feature_depth_profile(feature.feature_id)
        print(radius, feature.feature_type, len(profile['openings']))
```

The [first tetrahedron](../regular_tetrahedron/index.md) uses smaller
separations and carbon radii. At the same 1.4 Å probe its center is
already enclosed. Both the atom positions and their radii matter.

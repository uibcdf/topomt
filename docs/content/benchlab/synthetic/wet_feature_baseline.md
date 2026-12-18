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
tetrahedra that hold the regions. The [contact calculation](../../user/reading_topography.md#which-atoms-can-the-probe-touch)
finds four atoms the probe can touch from each pocket. Only two are
common to both.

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

## Does an empty registry mean the probe cannot fit?

Consider a 1.4 Å probe inside a [closed shell](closed_shell/index.md).
The 15 local regions that hold the probe center form a single enclosed
space. Remove six atoms to make a [shell with an opening](shell_with_opening/index.md).
Now 22 local regions form one connected space with a way out. The deepest
region lies eight graph crossings from an exposed region.

| System | Probe (Å) | `min_size` | Connected regions | Physical openings | Registered features |
| --- | ---: | ---: | ---: | ---: | --- |
| Closed shell | 1.4 | 0 | 1 | 0 | `VOI-1` |
| Shell with an opening | 1.4 | 0 | 1 | 1 | `POC-1` and its mouth `MOU-1` |
| Same open shell | 1.4 | 1000 | 1 | 1 | None |
| Regular tetrahedron | 1.7 | 0 | 0 | 0 | None |

The last two runs both return an empty list from `topo.to_records()`.
In the shell, the size filter hides the pocket and its mouth together.
The filter counts distinct tetrahedra supporting the component. Here
`min_size=22` keeps the pocket and `min_size=23` already hides it.
In the tetrahedron, the independent reference confirms that no center fits.
**An empty list alone cannot tell you why.** On the original
`shared_faces` result, call [`topo.get_center_volume_balance()`](../../user/reading_topography.md#how-much-space-can-the-probe-reach-from-outside).
The open shell still contributes about 119.934 Å³ with
`reporting='below_min_size'` at the cutoff of 23. The tetrahedron
has an empty component table and exactly zero habitable volume.
Use `min_size=0` to register all the shell findings again.

## What the first seven profiles establish

The reference and DFND used the same coordinates, atomic radii and
probe in each calculation. The tetrahedron and gates use packaged
PDB coordinates. Both shells use the full-precision positions of the
72-atom parent, retaining source indices 6–71 in the open shell.
We checked the ownership of individual
free positions and hull patches, then compared the public records with
DFND. Python and Rust agreed on all seven profiles and the extra
filtered query. The checks establish
connectivity and transfer of the reported assignments for these inputs.
They leave the interpretation of shape, wall area and volume open.

Download the {download}`tetrahedron and gate observations <artifacts/wet_feature_baseline_v1.json>`
or the {download}`shell observations with the filter control <artifacts/wet_shell_baseline_v1.json.gz>`.
Continue with the [three-arm tube](branched_tube_y/index.md#which-three-mouths-belong-to-the-channel)
to identify a channel's three mouths among nine. Then follow the
[center of a four-window chamber](chamber_with_four_windows/offset_window.md#which-void-contains-the-center-after-the-windows-close)
as the windows close. The [window and wall controls](public_projection_audit.md)
compare the public results under two connectivity policies.

## Can the probe leave from here?

The middle of the [tube](straight_tube_narrow_dense/index.md) and the
[groove](surface_groove/index.md) both have a path to the exterior. In
the tube the probe must first travel along the passage. In the groove it
can leave straight upwards. We tested seven positions in each system
using the [same definition of local escape](local_exits_and_walls.md).
Every row below has one connected region for the probe center.

| System | Probe (Å) | Parent | Physical openings | Mouth children | Positions with a local exit |
| --- | ---: | --- | ---: | ---: | ---: |
| Narrow tube | 1.2 | `Channel` | 2 | 2 | 0 of 7 |
| Narrow tube | 1.4 | `Channel` | 2 | 2 | 0 of 7 |
| Surface groove | 1.4 | `Pocket` | 1 | 1 | 7 of 7 |
| Surface groove | 2.2 | `Pocket` | 1 | 1 | 7 of 7 |
| Regular lattice | 0.4 | `Percolating` | 49 | 0 | 7 of 7 |
| Displaced lattice | 0.4 | `Channel` | 49 | 49 | 7 of 7 |

You can recover the openings through the parent's
[depth profile](../../user/reading_topography.md#can-the-probe-cross-a-lattice).
The last column requires a separate geometric test in BenchLab.
For the tube we rechecked the path to both ends and the continuous
cover of the 31 hull triangles that meet the central interval with
padding. The molecular reader supplied an atomic radius one binary64
step larger than in the original survey. All 168 first-contact distance
intervals changed slightly. The atoms hit first stayed the same.

### Does the biggest opening take most of the paths?

In the displaced lattice, going straight up from any of the seven
positions reaches the [broad opening](pathological_jittered_cube/lattice_exposure.md).
It accounts for 97.30% of the open area. Now start a walk in the local
region containing the position. At each step choose uniformly among
the free crossings, including exits. What is the probability of leaving
through that same opening first?

Download the {download}`displaced lattice result <artifacts/wet_pathological_jittered_cube_v1.json.gz>`.
The example uses the saved public mouth profile and the positions that
BenchLab located on this particular mesh.

```python
import gzip
import json

with gzip.open('wet_pathological_jittered_cube_v1.json.gz', 'rt') as stream:
    (row,) = json.load(stream)['profiles']

channel = next(f for f in row['public'] if f['type'] == 'channel')
mouths = {o['id']: o['mouth_id'] for o in channel['openings']}
routes = {r['id']: r['mouths'] for r in channel['passage']['regions']}
for station in row['wall']['stations']:
    (region,) = station['region_ids']
    mouth = mouths[station['exit_opening_id']]
    probability = routes[region][mouth]['first_exit_probability']
    print(station['axial_A'], region, mouth, f'{probability:.1%}')
```

| Position along x (Å) | Local region | First exit through `MOU-16` |
| ---: | ---: | ---: |
| −4.5 | 459 | 18.2% |
| −3.0 | 458 | 20.0% |
| −1.5 | 262 | 21.7% |
| 0.0 | 278 | 28.5% |
| 1.5 | 278 | 28.5% |
| 3.0 | 41 | 29.3% |
| 4.5 | 36 | 49.4% |

The broad opening is the most likely individual exit at every station.
The other 48 together are more likely in every row. The walk gives each
crossing the same weight regardless of area. It also treats two positions
in region 278 identically. These probabilities describe that graph model.
Predicting escape by a diffusing molecule would require a transport model.

Download the corresponding {download}`regular lattice <artifacts/wet_pathological_perfect_cube_v1.json.gz>`,
{download}`narrow tube <artifacts/wet_straight_tube_narrow_dense_v1.json.gz>` and
{download}`surface groove <artifacts/wet_surface_groove_v1.json.gz>` results.
In the regular lattice the upward paths reach opening 10 on `PRC-1`.
It has no registered mouth, so the channel mouth query does not apply.

## What the full panel checks

Across 15 molecular queries and six queries with supplied coordinates
and radii, the independent reference agrees with strict DFND on the
connected regions and their openings. The registry preserves the
assignments in all 21 profiles. Together they contain 57 finite
components, 132 physical openings and 78 registered mouths. These totals
count each probe separately. The two lattices alone supply 98 openings.

The checks establish which spaces communicate and what the reader can
recover. The family names still require independent tests of shape.
For example, finding one way out of the groove explains its `Pocket`
assignment. It leaves open how to describe the shape of that depression.

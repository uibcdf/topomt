# Measure the junctions, arms and connector in three dimensions

Use the independently checked vacancy partition of the paired forks
and the four-arm crossing. Occupied lattice voxels are covered by
expanded spheres. We clip the free parts of the vacant voxels to
the hull, account for every region's contribution to each part, and
check that the volumes sum to the full accessible space.

| Control | Junction volume (Å³) | Arm volumes (Å³) | Internal connector (Å³) |
| --- | ---: | --- | ---: |
| Paired forks | 4.258452 per fork | 3.434707 per arm | 2.289805 |
| Four-arm crossing | 6.227099 | 5.724512 west/east, 3.434707 north/south | 0 |

The paired forks have 25 regions spanning physical roles. Any
whole-region assignment misplaces at least **2.072234 Å³** for
the registered voxel boundaries. The best of the retained graph
cuts misplaces **3.671294 Å³**. For the four-arm crossing, seven
regions span the junction and arms. The corresponding minimum
whole-region error is **3.563484 Å³**, attained by one of the
tested cuts. The voxel boundaries provide a measured reference
for these specific lattices.

On the [Y](../branched_tube_y/index.md), the two thinning orders
recover the same independently checked central volume when they
use the common limiting planes. The central piece contains no
original opening. Each outward cap retains one distinct mouth.
The thinned graph bands miss about 20.63 and 20.67 Å³ of that
central piece. The initial graph band misses 3.72 Å³ and includes
4.63 Å³ of excess volume. Correct terminal incidence can coexist
with a substantial difference in estimated extent.

The [junction query](../../../user/reading_topography.md#inspect-candidate-junctions)
lets you recover the candidate arms and corridors from a parent
ID. Use the clipped physical volumes to judge spatial extent.
The [section study](../curved_tube_120/section_partition.md#from-a-route-or-a-graph-to-a-candidate-section)
checks that both connector boundaries interrupt the paired route.
The same central test in the four-arm crossing leaves the north
and south mouths incident on both sides.

{download}`Physical parts and all alternative-cut errors <physical_parts_v1.json.gz>` ·
[Registered protocol](physical_parts_protocol.md).

```{toctree}
:hidden:

physical_parts_protocol
```

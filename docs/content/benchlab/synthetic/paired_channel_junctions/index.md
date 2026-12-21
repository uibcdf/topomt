# Two nearby junctions in one channel

Can four mouths be assigned to two local junctions? Start with the
[four-arm crossing](../four_arm_crossing/index.md). Move the northern arm
2.5 Å west and the southern arm 2.5 Å east of the original junction. The
east–west corridor now joins two three-way forks 5 Å apart. All four mouths
and the number and radii of atoms are preserved.

## The atomic reference

At a probe radius of 0.9375 Å the independent all-atom calculation finds
one connected component and four openings. Removing the two cubes of
half-width 1.25 Å centered on the forks separates four terminal arms and
one interior passage. The west and north arms meet the left cube, the
east and south arms meet the right, and the interior passage reaches both
cubes. Ten checked axial segments give continuous transit. Occupied
voxels and their diagonal contacts exclude shortcuts between the separated
arms. {download}`Atomic input <input_v1.json>`
· {download}`Checked whole-hull and local reference <reference_v1.json>`.

## What DFND recovers

The strict DFN has 52 wet regions in one component with four openings.
The graph procedure uses detours between mouth triples to grow candidate
junctions. Its first qualifying width keeps both junctions and the corridor
joining them. Only afterwards are the reference centers and mouth names
used to check which junction is which.

| Detour above each triple's minimum | Junctions and arms |
| ---: | --- |
| 0–1 hops | The candidate regions still leave alternative routes between terminal arms. |
| 2–3 hops | Two degree-three junctions with one internal corridor. West and north meet on the left, east and south on the right. |
| 4–5 hops | The growing bands have merged into a single degree-four zone. |
| 6 hops | The band touches a mouth and the scan ends. |

At the first qualifying width each band contains eight regions. Either
removal order leaves four per junction. The orders select different
regions, but each retained group supports the corresponding construction
center. The maximum witness displacement along any coordinate is 1.25 Å.
The supporting tetrahedra extend to 2.5 Å. This control resolves the two
forks at a specific graph scale and illustrates how widening the band
can erase an internal arm. [Shared experiment and selection rule](../four_arm_crossing/protocol.md)
· {download}`DFND graph, all widths and spatial comparisons <dfnd_v1.json>`.

## What happens to the corridor between the forks?

At x = 0, the section in the paired system has a single free piece
with an area of 0.407–0.418 Å² and reaches neither the northern nor
the southern mouth. At the same plane in the [four-arm crossing](../four_arm_crossing/index.md#what-the-center-section-meets),
one free piece reaches both mouths and has an area of 8.72–8.81 Å².
These section bounds come from the atomic geometry.

The free portion of the reference voxel between the forks measures
**2.290 Å³**. We tracked how much of it each graph cut assigns to a
junction, to the corridor between junctions, or to other regions.

| Graph cut | Junction degrees | Volume kept in the connector (Å³) | Volume assigned to junctions (Å³) |
| --- | --- | ---: | ---: |
| Detour width 2 or 3 hops | 3 and 3 | 1.944 | 0.345 |
| Ascending tie order after thinning | 3 and 3 | 2.290 | 0.000 |
| Descending tie order after thinning | 3 and 3 | 1.944 | 0.345 |
| Detour width 4 or 5 hops | 4 | 0.000 | 2.218 |

Both thinning orders identify the same pairs of arms and place the
witness means 0.884 Å from the respective construction points.
The ascending order keeps the whole connector voxel and also
assigns 2.702 Å³ outside it to the connector. The descending order
assigns 0.345 Å³ outside it and leaves 0.345 Å³ of the reference in
the junctions. That tradeoff survives both backends. At larger
widths the single junction absorbs about 97% of the reference
connector and there is no separate interior arm in the cut.

These scores use the original junction and connector voxels as
fixed physical targets. The [protocol](corridor_protocol.md) gives
the transverse sections and scoring rules and the
{download}`replay data <corridor_observations_v1.json.gz>` keep the
individual and pooled volume intervals.

The [motif extent audit](../two_chamber_tube/motif_extent_audit.md#the-connector-between-the-forks)
compares the surviving cuts and reports stable, disputed and
unassigned volumes separately.
The [physical partition](physical_parts.md) measures every arm,
both junctions and the intervening corridor, including fractions
of wet regions that cross a boundary.
The [inferred boundaries](inferred_boundaries.md) locate the two
forks and delimit their connector directly from the approach geometry.

```{toctree}
:hidden:

physical_parts
inferred_boundaries
inferred_boundaries_protocol
inferred_boundaries_refinement_protocol
```

Replay the independent reference and native measurement from the checkout.

```bash
python -m devtools.benchlab.atomic_junction_reference paired_channel_junctions reference.json
python -m devtools.benchlab.atomic_junction_study paired_channel_junctions dfnd.json
```

The [joint section study](../chamber_with_four_windows/joint_partition.md#other-connected-passages) isolates the connector by blocking its two transverse boundaries together.

```{toctree}
:hidden:

corridor_protocol
```

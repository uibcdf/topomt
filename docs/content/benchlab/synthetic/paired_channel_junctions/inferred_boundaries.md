# Where do the two junctions end and their connector begin?

We start with the first graph band that resolves the original mouths
and their affiliations. In the paired system, two arms approach
each junction from the outside. DFND samples cross-sections centered
between their walls and extends their inward directions to locate
the junction. The two fitted points coincide with the independent
construction centers, 5 Å apart. The probe can travel along the
segment that joins them. On the matched four-arm crossing, the
four inward directions recover a single center.

Starting at each fitted point, we place transverse cuts on the
outgoing arms, including at both ends of the connector. We vary
the distance of all the cuts together. A valid partition must
preserve the original separate arms and the links from each
junction to its arms and, where applicable, to the connector.

| Offset from each center | Paired junctions | Four-arm crossing |
| --- | --- | --- |
| One probe radius | Four extra enclosed pieces | Four extra enclosed pieces |
| 1.25 probe radii | First valid sampled partition | First valid sampled partition |
| 1.5, 1.75 and 2 probe radii | Valid with different extents | Valid with different extents |

The first passing offset is 1.172 Å on both lattices. At one probe
radius, the four extra pieces carry about 0.0196 Å³ each. At two
probe radii, the cut arrangement still preserves each original
arm, but assigns more of their volume to the junctions and leaves a
shorter connector.

| Region or comparison | Independently checked reference | Cuts at 1.25 probe radii | Cuts at 2 probe radii |
| --- | ---: | ---: | ---: |
| Each paired fork (Å³) | 4.258 | 3.707 | 6.752 |
| Corridor between the forks (Å³) | 2.290 | 2.652 | 0.627 |
| Center of the four-arm crossing (Å³) | 6.227 | 5.469 | 9.552 |
| Paired system volume assigned to a different role (Å³) | 0 | 1.103 | 4.987 |
| Crossing volume assigned to a different role (Å³) | 0 | 0.758 | 3.325 |

The offsets were judged by connectivity before comparison with the
reference volumes. The smaller passing offset substantially improves
the physical assignment on these two systems. The other passing
cuts show that the same junction and arm connectivity can support
different extents.

The [public channel query results](../branched_tube_y/junction_decision.md#crossings-interior-arms-and-a-matched-bend)
recover these arm assignments and the first passing offset from the
registered parent.

[Initial protocol](inferred_boundaries_protocol.md) ·
[Offset refinement protocol](inferred_boundaries_refinement_protocol.md) ·
{download}`Paired junctions, five offsets and reference bounds <inferred_boundaries_v1.json.gz>` ·
{download}`Four-arm crossing, five offsets and reference bounds <../four_arm_crossing/inferred_boundaries_v1.json.gz>`

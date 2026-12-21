# Delimit both chambers from the detected throat

The [supplied-plane study](throat_volumes.md) already measured the
volume on either side of this tube's narrow ring. Here DFND supplies
the position of the cut. We ask whether the detected throat leads to
the same two rooms, even when the cut passes through a wet node.

## From the parent ID to two volumes

Call `get_feature_axial_throat` on the registered parent. Draw a
plane through the returned minimum, perpendicular to the opening
chord. Each room is the free volume on one side of that plane,
within the hull of the atom centers. Compute the contribution of
each wet region to both rooms, and check that their combined
contribution recovers its full volume.

In both tube variants and on both meshes, the cut falls at
**x = −2.5 Å** at the starting and last connected probes. At the
first separated probe, keep the last plane as a fixed selection and
check how it divides the new graph.

## What survives subdivision?

At a probe radius of 2.15 Å, the region that crosses the plane
on the 20-site mesh contributes **0.035262 Å³ to each room**.
The 16-site mesh has a matching cut along cell faces, so each of
its regions contributes to just one side. Both meshes recover the
same side volumes within the independently checked bounds.

| Tube at 2.15 Å | Left room (Å³) | Right room (Å³) |
| --- | ---: | ---: |
| Throat first | 1.893008 | 26.316517 |
| Narrow interval | 1.841114 | 26.316517 |

The validator checks that each clipped room is connected. The
carrier triangles and incident wet regions identify the same
original mouth on each side. The artificial section connects the
two rooms in the open tube. At the first separated probe, the
20-site mesh still has two wet pieces in the central tetrahedron.
Each belongs entirely to its own room and each room retains its mouth.

This experiment delimits volumes on a straight axial control.
For a curved route, the orientation and extent of its separating
surface need their own geometric and connectivity checks.

The [physical section query](../curved_tube_120/section_partition.md#chamber-windows-and-probe-size)
also checks the near-closure interval. It compares its wet-region
fractions with the independent room measurements below closure.

{download}`Per-region volume and opening records <inferred_chambers_v1.json.gz>` ·
[Registered protocol](inferred_chambers_protocol.md).

Run from a source checkout and give the replay a fresh output path.

```bash
python -m devtools.benchlab.inferred_chambers chambers.json.gz --backend python
```

```{toctree}
:hidden:

inferred_chambers_protocol
```

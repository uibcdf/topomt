# Four arms meeting at one crossing

Four mouths can surround one crossing or two separate forks. This control
puts the four corridors through one point. Its [paired-junction companion](../paired_channel_junctions/index.md)
keeps the same atom count, spacing, sphere radii and number of mouths.
The [four-window chamber](../chamber_with_four_windows/index.md) keeps the
same arms and changes only two cap radii to measure central enlargement.

## The atomic reference

Take a 7 × 5 × 3 grid with 2.5 Å spacing. Leave the east–west and
north–south lines through the origin empty and place an atom of radius
1.25 Å at each of the remaining 94 positions. The center of a 0.9375 Å
probe can traverse each empty line. The eight outer corners define the
atomic-center hull used for the study.

The all-atom reference finds one connected accessible volume with four
distinct hull openings. Each occupied lattice site blocks its complete
half-spacing voxel. Every step along the two empty axes clears all atoms
by at least 0.3125 Å after accounting for the probe. Removing the closed
cube of half-width 1.25 Å about the origin separates the four named arms.
The voxel and segment checks supply an independent local test in addition
to the global count. {download}`Atomic input <input_v1.json>`
· {download}`Checked whole-hull and local reference <reference_v1.json>`.

## What DFND recovers

At the same radius the strict DFN has 49 wet regions, one finite component
and four openings. From the graph alone, the smallest detour band already
separates four arms. Four regions form the crossing (7, 15, 18 and 39).
Removing them leaves each complete mouth in its own connected piece.
Both removal orders retain those four regions and all four support the
construction origin. The degree stays four from zero through seven
additional hops of detour.

Every retained free witness lies inside the reference cube. The largest
coordinate displacement of a witness is 1.25 Å, while a corner of a
supporting tetrahedron reaches 2.5 Å. The tetrahedra bound the regions
and include solid material. These measurements leave room for uncertainty
in the spatial extent even on a correctly identified crossing.
[Experiment and selection rule](protocol.md)
· {download}`DFND regions, detour bands and spatial comparisons <dfnd_v1.json>`.

## What the center section meets

In the plane x = 0, a single free section reaches both the north
and south mouths. Its area is 8.72–8.81 Å². The
[same section in the paired system](../paired_channel_junctions/index.md#what-happens-to-the-corridor-between-the-forks)
has one internal free piece and an area of 0.407–0.418 Å².
Keeping the opening incidences makes the difference visible even
when the graph reports one degree-four region for both systems.

The four-region cut in this control misses 0.803 Å³ of the original
junction voxel and extends 3.366 Å³ outside it. Its witness mean
coincides with the construction point. The position of the witness
mean and the extent of the full free volume capture different
properties of the crossing.

To replay the independent reference and the native measurement from the checkout:

```bash
python -m devtools.benchlab.atomic_junction_reference four_arm_crossing reference.json
python -m devtools.benchlab.atomic_junction_study four_arm_crossing dfnd.json
```

The [physical-part comparison](../paired_channel_junctions/physical_parts.md)
quantifies volume shared by the central junction and its four arms.
The [inferred-boundary study](../paired_channel_junctions/inferred_boundaries.md)
recovers a single center here and compares the four outgoing cuts.

```{toctree}
:hidden:

protocol
```

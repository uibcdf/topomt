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

To replay the independent reference and the native measurement from the checkout:

```bash
python -m devtools.benchlab.atomic_junction_reference four_arm_crossing reference.json
python -m devtools.benchlab.atomic_junction_study four_arm_crossing dfnd.json
```

```{toctree}
:hidden:

protocol
```

# Three identical sections and one chamber window

Imagine looking down the east arm. At 2.5, 5 and 7.5 Å from the
center, the opening has exactly the same outline. Which one marks the
end of the chamber? The person who built this system chose 2.5 Å.
**The outline alone cannot tell us that.** The same eight disks
constrain a probe center in all three planes.

Now change the walls. Could a long, narrow slot indicate that we
are still inside the chamber? The [previous study](fixed_sections.md)
left several ways to divide the same connected space. Here we look
at what the shape of a section can add to that picture.

[Explore the sections in Jupyter](inspect_window_shape.ipynb).
To run the notebook locally, save both files in the same folder.

{download}`Notebook <inspect_window_shape.ipynb>` ·
{download}`Sections and topology checks <window_shape_v1.json.gz>`

## Move the window or tighten the throat

Read each row from left to right. In the second row the **throat**
far along the arm gets narrower. In the third row two opposite
walls recede near the center, extending the chamber as far as the
next plane. This moves the **window** where the arm begins. In the
fourth row both changes happen together.

```{figure} window_shape.png
:width: 570px
:alt: The first row has three identical openings. The distal edit shrinks the last one. Extending the chamber elongates the first one. Enlarging one atom indents its left edge.

The colored area is open to the center of a 0.9375 Å probe. All
squares have the same scale. In the last row the dashed line traces
the original opening. Each outline is drawn from the atoms that can
obstruct that section.
```

To measure elongation, spread points uniformly over the open area.
Compare their variances along the longest and shortest principal
axes. Divide the difference by their sum. A square and a circle
both score zero. A long thin slot approaches one. The
[registered rule](window_shape_protocol.md) takes the least elongated
section. When several have proven zero elongation, it picks the first
one from the center.

| East arm | Tied sections (Å) | Chosen (Å) | Design (Å) |
| --- | --- | ---: | ---: |
| Original | 2.5, 5, 7.5 | 2.5 | 2.5 |
| Distal throat tightened | 2.5, 5, 7.5 | 2.5 | 2.5 |
| Chamber extended | 5, 7.5 | 5 | 5 |
| Both changes | 5, 7.5 | 5 | 5 |
| One larger atom | 5, 7.5 | **5** | **2.5** |

Tightening the throat reduces its free area from 0.412 to 0.100 Å²
while preserving equal spread along both axes. Extending the chamber
raises elongation in the first plane from zero to between 0.714 and
0.731. This lets us exclude the first plane. Choosing between the
other two still takes a convention.

## How one atom changes the answer

Start again from the original arm. Increase the radius of one wall
atom by **0.078125 Å**. The left edge moves inward. Elongation at
2.5 Å is now between 0.119 and 0.138. The rule moves the window
an entire lattice step to 5 Å.

The same thing happens at the west window of the
[displaced pair](../chamber_with_two_offset_windows/index.md).
Shifting that opening back by 0.546875 Å aligns both the bounding
boxes and all the disks that intersect them. The two errors share
one local geometry. In the [symmetric displacement](../chamber_with_laterally_offset_window/index.md),
the shifted window keeps its zero score.

For the five systems in the table the independent validator finds
one connected region with four windows in the specified chamber box
and one connected region with four exterior openings in the full hull.
DFND agrees on the full hull. The 57 local DFN regions in the original
and the 61 in the extended model each form **one channel with four
mouths** in `Topography`. The chamber cut is an experimental
interpretation inside that channel.

## What does the shape resolve?

On all [five meshes](branch_mesh.md) of the tighter staggered chamber,
the north section at 2.5 Å is elongated and the one at 5 Å has a
zero score. The north choice is unique. All three east sections
tie. In the [two internal necks](../chamber_with_two_internal_necks/index.md)
example, the slot persists for two planes and only 7.5 Å scores zero.

Across 56 sections, the 21 arm observations include repeated meshes
and related geometries. Eight have a unique minimum, seven of which
match the design. Thirteen require the tie convention, which matches
twelve designs. No decision is pending on numerical precision.
These counts describe the controls and cannot estimate accuracy on
unseen systems.

The shape helps describe a passage. To tell where a chamber ends,
we still need to examine **what lies on either side of the section**.
In particular, the [four admissible partitions](fixed_sections.md#how-much-does-the-reference-tell-us)
remain available for review.

Next, [measure the connected volume on both sides](window_sides.md)
and see how the choice changes with the distance from each plane.

## Reproduce the study

The figure uses a grid for display. The measurements enclose area
and moments by subdivision, check area against a separate planar
integral and certify exact zeros by quarter-turn symmetry. Run the
full independent topology checks from the checkout with one worker
and a disposable output path.

```sh
python -m devtools.benchlab.window_shape sections.json.gz
python -m pytest -q tests/test_window_shape.py
```

```{toctree}
:hidden:

window_shape_protocol
inspect_window_shape
window_sides
```

# Do different cuts delimit the same region?

Several sections can isolate the same openings and still leave different
amounts of space in the middle. To compare two cuts at a fixed radius,
we subdivide the space available to the probe center by all their planes.
We then block or restore the patches specified by each cut. Pieces common
to both selections count once. Pieces included in just one give the
symmetric-difference volume.

The [protocol](boundary_alternatives_protocol.md) fixes the candidate
selection and test geometry. A separate construction on verified power cells
checks each connected piece, blocked patch and original opening incidence.
The center landmarks label the pieces after candidate selection.

## The three-arm tube

The two graph thinning orders give candidate frontiers for the three arms.
A graph tie enters the comparison as a separate candidate, even if two
stations end up selecting the same free patch. The procedure runs at
2.35 and 2.40 Å. We compare extents at each radius within its own capture.

At 2.35 Å all eight candidates separate the arms by their original
mouths. Their central pieces range from **46.76 to 53.06 Å³**, with
pairwise symmetric differences up to **8.39 Å³**. Some cuts leave
additional pieces without a mouth.

At 2.40 Å the five thinned candidates give the same center of
**57.66 Å³** and leave two mouths in one outer piece. The first band
from the [earlier joint partition](../chamber_with_four_windows/joint_partition.md#other-connected-passages)
separates all three arms and gives a center of **33.76 Å³**. The two
center extents share **20.20 Å³**, and their symmetric difference is
**51.03 Å³**. The mouth grouping supplies a check that a repeatable
center volume alone cannot provide.

## A window can move inside its plane

In the [chamber with two offset windows](../chamber_with_two_offset_windows/index.md),
the two axial stations are inaccessible at 0.9375 Å. The four-mouth
channel still exists. Moving the stations laterally to the registered
windows makes all four cuts available, one per arm. Their joint cut
leaves a center of **16.105036 Å³**, in agreement with the independent
box integral.

At 1.328125 Å the probe fits in a physically enclosed center with no
original opening. All four recentered stations are now inaccessible.
The independent enclosed volume is **4.169772 Å³**. At the smaller
radius the center is isolated by the supplied cuts.

## A broad window can have more than one track

On the [wide blind arm](../channel_with_wide_blind_side_arm/index.md),
the two stations in the plane at 2.5 Å select the same free patch. The
piece containing the distal landmark is identical for both choices.
Shifting the whole cut to 3.125 Å changes the extent of that piece.

The distal extent falls from **13.518134 Å³** to **11.734682 Å³**.
The smaller piece lies inside the larger one. Their exclusive volume
is **1.783452 Å³**. Both cuts retain the two original mouths on the
trunk side.

The independent upper boxes recover the distal volumes at both positions.
With the plug in place, the original tip lies in an enclosed component.
The three trial stations are inaccessible.

## Different wall routes can cross one planar patch

On the [surface with two depressions](../surface_depressions_with_interior_bypass/index.md),
the northern and southern wall passes and the upper bypass all select
the same free patch on the full-height middle plane. Blocking it
separates the left and right points within the finite hull. Both pieces
are incident on the same original opening. The independent section at
the prescribed cap contains two separate wall apertures. These are
distinct route constraints within the full-height patch.

## Replay the comparison

Download the observations for the {download}`Y at 2.35 Å <boundary_alternatives_235_v1.json.gz>`,
{download}`Y at 2.40 Å <boundary_alternatives_240_v1.json.gz>`,
{download}`offset chamber <../chamber_with_two_offset_windows/boundary_alternatives_v1.json.gz>`,
{download}`wide arm <../channel_with_wide_blind_side_arm/boundary_alternatives_v1.json.gz>` and
{download}`surface <../surface_depressions_with_interior_bypass/boundary_alternatives_v1.json.gz>`.
The [development record](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/DFND/boundary_alternatives.md)
identifies the controls, commands and bounds. Use the
[public joint partition](../../../user/reading_topography.md#what-space-do-several-sections-delimit-together)
to inspect each candidate on its parent. The shared-arrangement comparison
is available in this BenchLab study.

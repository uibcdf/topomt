# The chamber cores and the deepest part of the tube

Which part of the tube can hold the largest probe? Which part is
the most crossings away from a mouth? The first question measures
capacity where a probe center sits. The second measures depth on
the network at a fixed radius. This tube puts the two answers in
different places.

## Capacity peaks in the chambers

On each half of the tube, the largest free sphere is centered on
the axis where the clearances from the middle and end rings are
equal. The two centers lie at $x=\pm3.23762$ Å. Their limiting
probe radius is 3.08847 Å, with contact excluded at the limit.

DFND recovers two enclosed regions at 3.08 Å and none at 3.09 Å.
Each branch later opens to its own end, and the branches join
inside the tube between the 2.20 and 2.15 Å samples. This agrees
with the independent power-cell validator at all six sampled
radii. The geometric limit for the join is 2.17830 Å.

The [public capacity motif query](../../../user/reading_topography.md#follow-capacity-cores-as-the-probe-radius-changes)
recovers these events directly from the channel registered at
2.15 Å. The bounds are the same on both meshes.

| Sampled event | Radius interval (Å) |
| --- | --- |
| Appearance of each lobe | (3.08, 3.09] |
| Access from each lobe to its own mouth | (2.78, 2.85] |
| First communication inside the hull | (2.15, 2.20] |

At 2.15 Å the original mesh supplies a route with three
crossings between the two witnesses. In the mesh with buried balls
those witnesses fall in the same wet region. Both routes verify
the interior join at the passing radius.

### Localizing both cores and the throat

The [axial capacity query](../../../user/reading_topography.md#locate-a-chamber-peak-and-the-throat-between-chambers)
recovers the same two peak locations and central throat on both
triangulations. The ring atoms 4–7 limit the throat. DFND and the
independent validator connect the chambers at
`0.21783008588991062 nm` and separate them at
`0.21783008588991065 nm`, the next representable radius.
The query returns an axial path and an off-axis detour that crosses
the same limiting point. The core locations and the throat each
retain their captured atom and region support.

### Measuring each chamber at a 2.15 Å probe

The two measured regions can also be
[registered within the channel](../../../user/reading_topography.md#register-the-chambers-within-the-channel).
Reading `part_of` from a chamber ID gives its clipped volume, the original
mouth and its portal at the captured probe.

The [chamber option](../../../user/reading_topography.md#measure-the-two-chambers-at-the-captured-probe)
places a section through the certified throat. The free patch
has area **0.003209507 Å²** and joins two connected rooms, each
with a probe-center volume of **7.923815790 Å³** and its own
original mouth. Independent clipped models verify both volumes
and locate the portal and mouth on distinct boundary patches
of each room.

In the twelve-site mesh every wet region contributes to one room.
The mesh with buried atoms has one wet region that straddles the
cut. It contributes **0.004265520 Å³** to each room. The physical
volumes and portal area agree across the two meshes.

## Hop depth peaks at the throat

At 2.15 Å, the narrow middle point belongs to the deepest plateau
of the network. To see how much that plateau depends on the mesh,
we added four small balls entirely inside the middle-ring balls.
This changes the triangulation while preserving the hull, the
clearance field and the space available to the probe center.

| Mesh | Maximum crossings from the nearest mouth region | Regions at maximum depth | Volume at maximum depth (Å³) |
| --- | ---: | ---: | ---: |
| Original twelve sites | 2 | 4 | 1.53105 |
| Sixteen sites, including four buried balls | 3 | 1 | 0.00853 |

The accessible volume inside the hull is 15.84763 Å³ in both runs.
Both deepest plateaus contain the middle axial point, yet their
volumes differ by a factor of about 179. The plateau measures
depth on a particular mesh. To delimit a chamber or throat in
space, report its geometric support as well. For an enclosed
region, depth from a mouth is undefined.

SciPy/Qhull supplied both meshes. The Python and Rust DFND clipping
backends agreed on the results for each mesh.

The [public depth motif query](../../../user/reading_topography.md#find-depth-cores-and-saddles)
recovers the single core and its cut directly from the channel ID on
both meshes. The regions incident to the axial witness coincide with
the reported plateau in each capture. At 2.85 Å the two enclosed
lobes return undefined depth.

{download}`Input and sample radii <core_field_input_v1.json>` ·
{download}`Recorded observations <core_fields_observations_v1.json.gz>` ·
{download}`Public depth motifs on both meshes <public_depth_motifs_v1.json.gz>` ·
{download}`Public capacity motifs, access and interior joins <public_capacity_motifs_v1.json.gz>` ·
[Study protocol](core_fields_protocol.md).

```{toctree}
:hidden:

core_fields_protocol
```

# Several boundaries can close a chamber together

A single section can remove one crossing of a passage. What if several
windows connect the same central chamber to its arms? In this study we
close a specified set of free patches at once and compare the result
with independently clipped power cells.

## Four windows open or closed

At a probe radius of 0.9375 Å, the captured feature reaches four
physical openings. Place one virtual barrier in each of its four
registered throat planes. The remaining pieces are the central region
and four arms. Each arm keeps its original mouth. The central region
has four separating interfaces and a probe-center volume of
**16.555093 Å³**. Its contributions from the original wet regions
agree with the independent central box calculation, including when a
plane divides one original region.

At 1.328125 Å the four registered stations are blocked by the expanded
atoms. The joint request is unavailable at all four stations. The
original capture already contains the central region as a void at this
probe size.

## Other connected passages

| System | Chosen sections | Result after the joint cut |
| --- | --- | --- |
| [Y tube](../branched_tube_y/index.md#can-three-transverse-sections-delimit-the-fork) | Three frontier witnesses from the first valid graph band at 2.4 Å. | Three arms with one mouth each and a central piece of **33.759559 Å³**. Its volume belongs to this choice of boundaries. |
| [Paired junctions](../paired_channel_junctions/index.md) | The two transverse reference planes at the ends of the connector. | Two lateral pieces with two original mouths each and a connector of **2.289805 Å³**, consistent with the independent connector box. |
| [Rejoining side arm](../channel_with_rejoining_side_arm/index.md) | Two distinct free patches in the same plane. | Each patch alone leaves a bypass. Blocking both yields two pieces with one original mouth each. The result also holds when one wall atom is shifted and enlarged, with both unblocked routes verified separately. |

The assigned walls cut the connected space available to the center of
the spherical probe. A center region with no original mouth here is a
piece delimited by the supplied sections. In the original four-window
capture it remains part of the channel. The query reports pieces,
volume bounds and original openings on the parent feature.

## Reproduce the comparison

The [protocol](joint_partition_protocol.md) specifies the candidate
selection and held-out atom change. The independent reference starts
with certified whole-hull cells and clips their verified edges. It
checks exact connectivity, original opening incidence and every
fragment of each selected patch. The chamber and connector use separate
regional volume references. The Y has a native volume measurement and
independently verified partition topology.

Download the {download}`four-window chamber replay <joint_partition_v1.json.gz>`,
{download}`Y replay <../branched_tube_y/joint_partition_v1.json.gz>`,
{download}`paired junctions replay <../paired_channel_junctions/joint_partition_v1.json.gz>` or
{download}`rejoining arm replay <../channel_with_rejoining_side_arm/joint_partition_v1.json.gz>`.
Each includes the selected stations, patch witnesses and original regions.
The [public example](../../../user/reading_topography.md#what-space-do-several-sections-delimit-together)
shows the corresponding call. The [development record](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/DFND/joint_physical_partition.md)
provides replay commands and reference locations.

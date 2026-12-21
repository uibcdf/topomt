# Which sections separate the passage?

A section can meet one route and leave others open. We clip the
probe-center space on both sides of the plane, find all its free
patches and block only the one that contains the selected station.
An independent construction slices the verified all-atom power
cells and checks the parts and their original openings.

## From a route or a graph to a candidate section

In the bend, both sampled area minima at 9.260 Å and the clearance
minimum at 13.490 Å separate its two mouths. The two area planes use
different normals at the same point. All three cuts are valid at
the captured probe and the location remains a choice.
{download}`Bend cuts <section_partition_v1.json.gz>`.

In the Y, we obtain one section from the frontier of each arm in
the first incidence-compatible graph band. Each separates its
own mouth from the other two. In the two linked forks, a section
of the connector separates the two pairs of mouths. The four-arm
crossing also separates on the middle plane, but the north and
south mouths span that plane and are incident on both sides.
{download}`Y cuts <../branched_tube_y/section_partition_v1.json.gz>` ·
{download}`Lattice cuts <../paired_channel_junctions/section_partition_v1.json.gz>`.

## Blind and rejoining arms

| Geometry | Free patches in the plane | Effect of blocking the main patch |
| --- | ---: | --- |
| Blind arm | 2 | Separates the original mouths |
| Rejoining arm | 2 | Leaves a bypass |
| Rejoining arm with the left gate closed | 2 | Separates the original mouths |
| Rejoining arm with one larger wall atom | 2 | Leaves a bypass |

In all four cases the selected patch is on the main passage.
The other patch supports a through route in both rejoining models
with the gate open. For the blind arm it leads into a piece without
a mouth. The blocked-gate intervention changes which side can
reach that piece. The records include volumes on each side and
contributions from the original wet regions.
{download}`Side-arm cuts and volumes <../channel_with_rejoining_side_arm/section_partition_v1.json.gz>`.

## Chamber windows and probe size

At 0.9375 Å, the four-window chamber has four open necks. Blocking
each neck isolates that window's mouth from the other three. The
central box contains **16.555093 Å³** of probe-center space. At
1.328125 Å, the central box still contains **4.585216 Å³** and the
center belongs to an enclosed component. All four neck stations
are unavailable for a section. The registered box allows the
volume comparison at a fixed spatial support.
{download}`Window and volume records <../chamber_with_four_windows/section_partition_v1.json.gz>`.

In the 20-site tube just below closure, the section separates the
two openings and a wet region contributes to both sides. The
two measured volumes agree with the independent clipped-room
bounds. Just above closure the station itself is blocked.
{download}`Threshold control <../two_chamber_tube/section_partition_threshold_v1.json.gz>`.

Use [the parent-ID query](../../../user/reading_topography.md#does-a-physical-section-separate-the-passage)
to test a proposed section. The [registered protocol](section_partition_protocol.md)
specifies the candidates, controls and comparison.

```{toctree}
:hidden:

section_partition_protocol
```

# Which pieces attach to all the arms?

A cut through a junction should leave the original mouths in separate
pieces. The center should also contact each of those pieces directly
across a blocked free patch. We test these two conditions separately.
The central piece must have no original mouth. Other enclosed pieces
remain visible in the cut result.

The [incidence protocol](incidence_gate_protocol.md) checks these
conditions on the same exact planar arrangement used to compare
volumes. When several choices pass, we report the common support and
the volume assigned to the center by only some choices. The
[graph-witness check](core_witness_protocol.md) then asks whether each
candidate contains the point witnesses of the regions with the smallest
sum of hop distances to the openings.

## Displace the junction and narrow one arm

The unequal junction has three different arm lengths. Of its 18
graph-frontier selections, 15 pass the incidence check and delimit
two distinct central extents. Three selections fail to separate
the original mouths. The result repeats after narrowing the west arm.

The reference voxel contains **4.828329 Å³** of free center volume
in both systems. The two admitted extents differ from this voxel by
**1.835647 Å³** and **1.036117 Å³**. The second extent misses and adds
approximately **0.518058 Å³** on either side. Comparing total volumes
alone would hide that difference.

The admitted extents share **4.828329 Å³**, and **1.144902 Å³** lies in
their union outside that common support. The common support and the
reference voxel have the same volume in this control, with different
spatial membership. Their documented overlaps with the voxel preserve
this discrepancy. The [matched bend](../matched_lattice_bend/index.md)
has two mouths and gives no three-arm candidate.

Both central extents contain the one optimum graph witness and the
independent construction origin. The added graph check therefore keeps
both spatial alternatives.

## Change probe radius on the Y

At 2.40 Å, the initial graph band remains the only admissible choice.
The five alternatives from the thinned graph leave two mouths in the
same piece. At 2.35 Å, all eight cuts separate the original mouths.
Five have no enclosed piece touching all three arms directly. The
other three offer small satellite centers that do not contain the
independent origin.

All three satellites contain the optimum graph witness. The same
physical witness occurs at both radii, **4.44 Å** from the origin.
At 2.40 Å the initial-band center contains both points. At 2.35 Å the
three admitted centers share only **5.00 Å³** and all miss the origin.
Checking inclusion of the graph witness still leaves this localization
failure visible.

The [original boundary comparison](../branched_tube_y/boundary_alternatives.md)
reports the larger pieces that contain the origin. Mouth grouping,
direct contact with the arms and localization answer different
questions about these cuts.

## Stagger the chamber closures

At 0.9375 Å, all four registered boundaries pass the terminal incidence
check in each chamber variant. They assign the same original mouth to
each named arm. Independent box integrals match the chamber and each
arm for all eight comparisons.

| North interior | Distinct extents | Shared chamber (Å³) | Disputed chamber (Å³) | Extents after local window checks | Disputed after local checks (Å³) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Wider | 4 | 21.060252 | 6.894668 | 2 | 2.770274 |
| Tighter | 4 | 19.482706 | 6.076491 | 4 | 6.076491 |

The higher-probe observations separate the two variants. At 1.318359375 Å
the center in the tighter variant can reach the eastern witness while
the internal northern plane is fully covered. At 1.337890625 Å the
center reaches neither witness in the tighter variant. At the same
larger radius, the wider variant retains the north witness and
separates the east witness. The center already has no original mouths at
both radii in both models. The [closure study](../chamber_with_staggered_arm_closures/index.md)
shows why a single probe radius fails to reproduce the intended spatial
cut in the tighter variant.

## Replay the checks

Download the {download}`unequal fork <terminal_incidence_v1.json.gz>`,
{download}`narrowed fork <../junction_with_narrow_arm/terminal_incidence_v1.json.gz>`,
{download}`matched bend <../matched_lattice_bend/terminal_incidence_v1.json.gz>`,
{download}`wider chamber <../chamber_with_staggered_arm_closures/terminal_incidence_wide_v1.json.gz>`,
{download}`tighter chamber <../chamber_with_staggered_arm_closures/terminal_incidence_tight_v1.json.gz>`
or {download}`Y comparison <../branched_tube_y/terminal_incidence_v1.json.gz>`.
The [development record](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/DFND/terminal_incidence.md)
defines the results, run commands and acceptance limits. The
study records alternative supports on a parent. Those supports
are candidates for future feature registration.

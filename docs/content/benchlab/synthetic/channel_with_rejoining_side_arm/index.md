# A side arm that rejoins the channel

Remove the single atom at the right gate of the
[blind arm](../channel_with_blind_side_arm/index.md). A probe at the
same distal position can now leave by the right gate while another route
runs directly along the main channel. The number of exterior mouths
stays at two. The [worked notebook](../channel_with_blind_side_arm/side_arms.ipynb)
places the two atomic arrangements and their gate-closing controls side by side.

## A circuit inside the hull

At a probe radius of 0.9375 Å, the independent all-atom validator finds
one connected volume with two hull openings. Both gate centers belong to
distinct free windows in the plane separating the side arm from the main
passage. Cutting out the two junction boxes leaves the west and east
terminal arms and **two interior corridors**, each incident to both
junctions. Continuous free paths along the direct and side corridors
form a loop that winds once around a blocked vertical column spanning the
hull. The loop cannot contract within the probe-accessible volume.
[Shared input and section proof](../channel_with_blind_side_arm/index.md#where-can-the-probe-go)
· {download}`Independent circuit and section reference <reference_v1.json>`.

| Open gates | Physically checked access from the distal point | Original channel regions on simple west–east routes | Distal regions on those routes |
| --- | --- | ---: | ---: |
| Both | Either interior window connects the side arm to the main passage. | 59 of 59 | 6 of 6 |
| Right only | The right window still gives access to both exterior mouths. | 34 of 55 | 0 of 6 |

In both states, public `Topography` returns one `Channel` with two
child `Mouth` features. With the left gate blocked, the remaining 21
channel regions form one side group attached to region 16, which contains
the independently fixed right junction center. With both
gates open, each of the 59 regions individually participates in at least
one simple west–east route. The physical winding is independently checked
on the atomic geometry. These graph counts alone do not establish a
noncontractible loop for a general input.
{download}`Right-window reference <left_blocked_reference_v1.json>`
· {download}`DFND profiles for both states and backends (JSON.gz) <rejoined_dfnd_v1.json.gz>`.

## Why the walkers can miss the return

The [spatial comparison](../channel_with_wide_blind_side_arm/index.md#how-far-does-the-arm-extend)
finds a depth group containing all the distal volume with just 0.072 Å³
from below the section. The second window still provides a return route.

For an uphill walk, each step must maintain or increase its minimum
distance from its entry mouth. With both gates open, only 33 of the 59
regions can reach the opposite mouth under this rule from each respective
orientation. All six regions containing the distal point fail in both
orientations, despite their participation in simple through routes.
An uphill trap therefore describes the walk constraint. Deciding whether
the probe must return through the same physical window takes additional
evidence. Python and Rust reproduce this distinction on all four controls.

The [bottom-up depth sweep](../channel_with_blind_side_arm/bottom_up.ipynb)
finds four local maximum plateaus when both windows are open, just as
in the original blind arm. With the return open, the six regions containing
the distal point enter at depths 8–10 and belong to one group at 8.
The independent winding and window checks establish the return passage.

```bash
python -m devtools.benchlab.side_arm_reference rejoined reference.json
python -m devtools.benchlab.side_arm_study rejoined dfnd.json --backend rust
```

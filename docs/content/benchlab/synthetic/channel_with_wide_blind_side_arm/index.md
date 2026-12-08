# A blind side arm with one wide window

Can a probe visit a blind arm on a simple route between two exterior
mouths? Widen the [narrow side arm](../channel_with_blind_side_arm/index.md)
by removing one atom. The right gate stays closed. Two lanes now cross
the same interior window. A probe can enter on one side and return on
the other. The observable to explain is the fate of a preselected point
near the end of the arm.

## What the independent validator establishes

The 135 atoms occupy a 7 × 7 × 3 lattice with spacing 2.5 Å. Their radii
are 1.25 Å and the probe radius is 0.9375 Å. The rectangle joining the
two axial lanes has at least 0.3125 Å of clearance, including the probe.
To count windows, cut the hull at the transverse plane and run the all-atom
validator on its upper half. On its original outer faces the lattice
spheres cover every boundary tile. Every accessible boundary patch of
the upper half must therefore belong to the cut plane. Both lane centers
land on the same certified patch. Restoring both gate atoms closes the plane.

| Measurement | Wide window | Plugged window |
| --- | ---: | ---: |
| Connected openings in the interior section | 1 | 0 |
| Exterior mouths of the full hull | 2 | 2 |
| Connected free volumes in the full hull | 1 | 2 |
| Distal point can reach the mouths | Both | Neither |
| Public Topography | 1 Channel, 2 Mouths | 1 Channel, 2 Mouths, 1 Void |

The west and east mouths stay connected in both states. The distal point
still fits the probe when the arm becomes enclosed. [Preregistered protocol](protocol.md)
· {download}`Geometry change and held-out points <input_v1.json>`
· {download}`Independent references <reference_v1.json>`.

## What the graph adds

On the original strict DFN, two routes cross the section without sharing
a region. Their region sequences are 23–25–33–31 and 24–34, each
connecting a different pair of the registered below/above points. Both
routes use a seam. Counting only ordinary shared faces loses that evidence.
Every one of the 63 wet regions lies on a simple west–east route,
including all four regions that contain the distal point. Neither uphill
orientation lets any of those four reach its opposite mouth. A physical
side arm can therefore be hidden from the simple-route complement even
when the geometry, DFN connectivity and public channel agree.

The bottom-up tree first brings together all four distal regions at 13
hops in a group of five. At 10 hops two deep groups merge into 17
regions. As the blade rises to 9, the growing group first touches the
registered central trunk point. At 7 the group contains regions incident
to all three trunk points. These levels locate the deep end and describe
its growth. A general rule for the spatial extent of an interior arm
remains open. In the plugged control the 16-region distal void has
undefined ocean depth.

Python and Rust give the same regions, public families, disjoint paths
and depth groups. Explore the [worked notebook](study.ipynb) or use the
[component analysis API](../../../dfnd/component_analysis.md) on a new DFN.
{download}`Download notebook <study.ipynb>` ·
{download}`Download both original backend observations <observations_v1.json.gz>`.

## How far does the arm extend?

Use the known transverse section at $y=2.5$ Å as a ruler. The reference
is the volume that the probe center can occupy on its distal side. For
every depth group containing the tip, count how much of that volume is
missing and how much trunk-side volume enters. Their sum is the spatial
error. The table shows the cut with the smallest error after comparison
with the reference. Choosing a cut on a new geometry requires its own
criterion. [Volume comparison protocol](extent_protocol.md)

| Open interior windows | Distal volume (Å³) | Best depth (hops) | Distal volume captured | Trunk volume included (Å³) | Total spatial error (Å³) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Narrow left | 7.498 | 8 | 100% | 0 | 0 |
| Wide left | 13.518 | 9 | 96.67% | 3.077 | 3.526 |
| Narrow right | 7.498 | 7 | 100% | 0 | 0 |
| Both narrow (return) | 10.127 | 7 | 100% | 0.072 | 0.072 |
| Plugged | 4.868 | Enclosed void | 100% | 0 | 0 |

In the wide case, 22 of the 63 original regions lie on the distal side.
Their union reproduces its volume exactly. At 10 hops the tree picks up
66.96% of the distal space, all on the correct side. At 9 it picks up
96.67%, with 0.450 Å³ still missing and 3.077 Å³ of trunk included. At
8 it contains the entire distal space and 6.829 Å³ of trunk. No single
depth cut reproduces the section. The two narrow controls do have an
exact cut, at different depths.

The return passage illustrates a second distinction. Its best cut
contains the entire distal volume with just 0.072 Å³ of trunk. The two
independent windows still allow the probe to enter on one side and leave
on the other. Agreement in volume evaluates the extent. The window
intervention establishes whether an arm is blind.

Each volume is enclosed by an all-atom integral on the original region
intersected with either half. The sum agrees with the separately integrated
half and full hull within $10^{-6}$ Å³. Zeros in the table have zero upper
bound. The notebook lets you change the gate state, inspect the original IDs
and compare every cut. {download}`Download all five volume profiles <extent_v1.json.gz>`
· [Compare another feature's support](../../../user/feature_extent.md).

```{toctree}
:hidden:

protocol
extent_protocol
study
```

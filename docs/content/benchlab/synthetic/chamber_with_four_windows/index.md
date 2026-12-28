# A chamber behind four windows

Can a four-arm junction also be a chamber? Two structures let us vary the
room available at the crossing while keeping all four corridors fixed. At a
probe radius of 0.9375 Å the strict DFN finds a four-way junction in each.
At 1.5625 Å the compact crossing is dry and the chamber still contains
**1.5513 Å³ of connected space**.

## Two atoms set the height of the central space

Start with the [compact crossing](../four_arm_crossing/index.md). Its 94
atomic centers form the walls of two perpendicular passages. Reduce the
radii of the atoms directly above and below the origin from 1.25 to 0.625 Å.
Their centers stay fixed. Beyond half a lattice spacing along either passage,
an unchanged neighbor on the roof or floor is at least as close as the
original cap of the same radius. The change in accessible space is therefore
confined to the center. Four planes 2.5 Å from the origin define the inner
windows. The space between those planes is our central volume.
[Fixed input and predictions](protocol.md) · {download}`Matched atomic input <input_v1.json>`

## What survives when the necks close?

At 0.9375 Å the independent all-atom validator finds one connected volume
with four exterior mouths in each structure. It also finds four distinct
windows in the central box. At **1.25 Å** the atoms in each neck plane cover
its entire cross-section, even at the axis where the probe first touches
them. Larger probes can still fit behind those closed windows.

| Probe radius (Å) | Compact crossing (Å³) | Wider chamber (Å³) | What happens at the registered origin? |
| ---: | ---: | ---: | --- |
| 0.9375 | 10.806709 | 16.555093 | Both admit the probe. |
| 1.25 | 1.708605 | 6.139624 | The probe touches the compact crossing. |
| 1.328125 | 0.661021 | 4.585216 | Only the chamber origin admits it. |
| 1.5625 | 0 | 1.551284 | Only the chamber has any space left. |
| 1.796875 | 0 | 0.218388 | The chamber origin still admits it. |
| 1.875 | 0 | 0.033345 | The probe touches the chamber origin too. |
| 2.03125 | 0 | 0 | Both central boxes are dry. |
| 2.5 | 0 | 0 | Both remain dry. |

Each positive entry at these eight radii forms one connected region.
At 1.25 Å six further voids lie in the arms of each structure, outside
the central box. Each volume interval in the reference is at most
$10^{-6}$ Å³ wide. A zero has zero upper bound.
{download}`Independent topology and volume bounds <reference_v1.json>`

![Connected central volume against probe radius for the compact crossing and wider chamber.](central_volume.png)

The probe can fit off-center after the origin is lost. We narrowed the
extinction interval by bisecting probe radius and checking the complete
central box against all 94 atoms. In both systems there are **four
disconnected regions** at the last radius that passes. Both Python and Rust
find all four and find zero at the first radius that fails.

| Critical radius for any central space | Probe still fits at (Å) | Central box is dry at (Å) |
| --- | ---: | ---: |
| Compact crossing | 1.545047 | 1.545105 |
| Wider chamber | 1.931152 | 1.931229 |

The table rounds the fitting radius down and the dry radius up. Nesting
puts the critical radius between them to within 0.0001 Å. The download
retains the exact sample radii. Throughout **1.545105–1.931152 Å** the
wider center admits the probe somewhere and the compact center is dry
everywhere. The earlier transition from one region to four lies between
sampled radii.
{download}`Bisection and certificate identities <extinction_v1.json>`

## How much does the open graph tell us?

At 0.9375 Å the two **unweighted regional graphs are identical**. Matching
each region by its four source atoms gives the same 49 nodes, 64 pairs of
adjacent regions and four sets of mouth regions. A hop distance or an
equal-neighbor walk with the same absorbing mouths therefore gives the same
answer on both. The terminal-distance rule selects regions 7, 15, 18 and
39 in both structures before it sees the
central planes. Removing them leaves one complete mouth in each of four
arms. Both thinning orders retain the same four regions. This degree remains
four from zero to seven extra hops of detour.

| Selected four-region group | Central volume captured (Å³) | Fraction of central space | Volume outside the central box (Å³) |
| --- | ---: | ---: | ---: |
| Compact crossing | 8.789338 | 81.33% | 0 |
| Wider chamber | 13.786986 | 83.28% | 0 |

Each supporting tetrahedron lies inside the central box. The junction group
locates a genuine meeting place in both structures. Its physical volume
and the radius range over which central space survives distinguish the
two interiors. At the open cut public `Topography` contains one `Channel`
and four `Mouth` features in each case. After closure it records the
enclosed components as `Void` features. An automatic local `Chamber`
assignment remains a question for [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).

Open the [worked notebook](study.ipynb) to change the geometry, probe radius
or backend and inspect the measured support. To run it locally, save the
notebook and the three result files in the same directory.
{download}`Notebook <study.ipynb>` · {download}`Both DFND backends <dfnd_v1.json.gz>`

## Can the DFN find the chamber without its four window planes?

Closing the necks leaves seven separate voids. Which one occupied the
meeting of the four arms? The [chamber-tracking experiment](lineage.md)
follows free regions across probe radii, then measures how well they recover
the chamber when the necks reopen. A third structure changes just the upper
cap and tests the prediction away from the symmetric center.

The [paired neck and mouth controls](neck_controls.md) move one physical
constriction or extend the arm beyond it. They test the resulting change
in the chamber boundary against independent volumes for each arm.

The [bent-arm controls](elbow_controls.md) put two exterior mouths on
the same face. They show which distance ties lie in the arms and how
much accessible chamber volume depends on the undecided votes.

The [window expansion controls](window_expansion.md) widen one or both
flanks immediately beyond the east window. They measure whether that
extra space changes the chamber boundary inferred from the graph.

The [blind branch control](blind_flank.md) opens a side branch at the
same station and compares its graph and chamber votes with the straight arm.

The [offset window control](offset_window.md) moves the passage within
the plane that separates the chamber and the east arm.

The [section and volume check](../curved_tube_120/section_partition.md#chamber-windows-and-probe-size)
verifies each of the four marked windows and measures the same
central support before and after they close. The [joint partition](joint_partition.md)
checks which pieces remain when all four windows are blocked together.
The [nonaxial admission study](nonaxial_admission.md) shows how different
sections can keep the same four arms while changing the chamber extent.
The [contraction and reopening experiment](window_transition.md) asks
whether the narrowing of the next passage can resolve a tie between
two identical windows.
The [interval search](window_localization.md) locates a narrow
section even when it falls between two equally wide samples.
The [window with staggered walls](staggered_window.md) shows why
the smallest free area and the tightest fit along the axis can
occur at different positions. [Follow that passage](arm_area.md)
to see why a window can widen locally even when each successive
window along the arm is smaller.

```{toctree}
:hidden:

protocol
study
lineage
neck_controls
elbow_controls
window_expansion
blind_flank
offset_window
joint_partition
joint_partition_protocol
nonaxial_admission
```

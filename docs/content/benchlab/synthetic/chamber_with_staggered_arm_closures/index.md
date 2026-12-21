# A chamber with staggered arm closures

Can the connected region around the center, at one probe radius,
retain the full chamber and cut off the surrounding arms? This
case extends the north arm of the [wide-window control](../chamber_with_wide_window_and_distal_neck/index.md).
The east window stays at 2.5 Å, before two farther restrictions.
The north window is at 5 Å, beyond an internal restriction at
2.5 Å. The west and south windows are at 2.5 Å. The two north
cap radii start at 0.625 Å. After the initial geometry check we
made a paired variant with those two radii increased to 0.9375 Å.
Both use the same chamber, arm and witness positions.

The [shape study](../void_with_island/shape.md) compares principal
spreads across five meshes and twelve chamber boundaries. It also
checks centroids that straddle an interior measuring plane.

The [protocol](protocol.md) compares full-plane coverage and
component membership. The candidate positions come from the
aligned station scan. The independent reference locates the
four windows in the clipped chamber at the open radius of
0.9375 Å. A second reference on the full hull connects the
center to its four distinct exterior mouths.

## The two eastern and northern cuts impose different constraints

The east witness is at 3.75 Å, outside the chamber. The north
witness is also at 3.75 Å along its own arm and lies inside the
chamber. A probe should separate the first witness from the center
while retaining the second if one connected component is to
represent the registered chamber at that radius.

| Geometry | East window closes near (Å) | Internal north plane closes near (Å) |
| --- | ---: | ---: |
| Wider north interior | 1.328125 | 1.34477 |
| Tighter north interior | 1.328125 | 1.30258 |

In the wider variant, the measured late cut at 1.337890625 Å
meets both witness conditions. All four center-facing planes
then match the registered windows. The earlier cut at
1.26953125 Å already seals the center component from the
exterior. Its eastern boundary lies at 5 Å, beyond the chamber
window.

In the tighter variant, **no common probe radius** separates the
east witness from the center and retains the north witness.
At 1.318359375 Å a continuous path reaches the east witness,
while the entire north plane at 2.5 Å is covered. The east
path also fits at every smaller radius. At every larger radius
the north plane stays covered. These exact predicates prove
the claim for this model and these fixed witnesses. The table
of plane-closure radii supplies supporting context. An open
plane alone gives no guarantee of a path between witnesses.

At the late cut the tighter variant selects the correct east
window and stops too early in the north arm. Increasing a
single radius trades one correct boundary for another.

| Radius (Å) | Wider variant matches | Tighter variant matches |
| ---: | ---: | ---: |
| 1.26953125 | 3 of 4 | 3 of 4 |
| 1.318359375 | 3 of 4 | 2 of 4 |
| 1.337890625 | 4 of 4 | 3 of 4 |

DFND and the validator agree on the partitions of all fixed
witnesses and on the component opening counts in all eight
topology checks, including the open-probe cut of each model.

## Connect the volume observation to the full-hull component

The verified sleeves extend from 2.5 to 5 Å along each of the
two arms and have a transverse half-width of 1.25 Å. The
reported volume belongs to the local clipped component of
the fixed witness. A separate full-hull check establishes its
attachment to the center. This distinguishes free volume
lost from the center component from space that no longer fits
the probe.

At 1.26953125 Å the east sleeve still contributes about
**0.283609 Å³** to the sealed center component in both variants.
At 1.337890625 Å the tighter variant retains **0.162164 Å³**
in the north sleeve component after the internal plane
disconnects it from the center. In the wider model the
corresponding north sleeve component has **0.205088 Å³** and
stays connected to the center. The registered chamber includes
the north span at the open probe in both models.

[Inspect the closure order, the witness attachments and the volumes in Jupyter](inspect.ipynb).
{download}`Exact wider model <model_v1.json>` ·
{download}`Exact tighter model <tight_model_v1.json>` ·
{download}`Wider DFND <predictions_v1.json.gz>` ·
{download}`Wider independent evidence <reference_v1.json.gz>` ·
{download}`Tighter DFND <tight_predictions_v1.json.gz>` ·
{download}`Tighter independent evidence <tight_reference_v1.json.gz>`

Reproduce both models from the repository root.

```sh
python -m devtools.benchlab.multiarm_chamber predictions.json.gz
python -m devtools.benchlab.multiarm_chamber reference.json.gz --reference predictions.json.gz
python -m devtools.benchlab.multiarm_chamber tight_predictions.json.gz --tighter-north
python -m devtools.benchlab.multiarm_chamber tight_reference.json.gz --reference tight_predictions.json.gz --tighter-north
```

The six earlier arms remain controls for the per-arm closure
ranking. This case tests using one radius for all four arms.
In the tighter variant an east cut from the late radius and
a north cut from the earlier radius give the two reference
windows retrospectively. A detection rule still needs to
choose those cuts without the window labels and link the
retained spans back to the same chamber at the open probe.
The [local-window comparison](local_windows.md) tests that selection
and the attachment of all four arms. The [terminal control](terminal_control.md)
shows how widening the outer opening changes the radius tree
while leaving the order of the central joins intact. The
[branch walks](branch_attachment.md) compare first passage toward
the center and toward the next span on the open network.
[Graph boundaries](graph_boundaries.md) compares those walks with
flooding, minimum cuts and electrical currents.
The [five meshes](branch_mesh.md) keep the physical space fixed and
show when the same branch changes sides in the graph analysis.
The [volume and area study](branch_measures.md) follows the same
arms to see why the narrowest passage can lie beyond a window.
The [fixed sections](fixed_sections.md) show how often a walker
crosses toward the chamber and later reaches the opposite target.
[Window shape](window_shape.md) shows what changes when we tighten
a distant throat, extend the chamber or enlarge one atom.
[Two equal boxes](window_sides.md) compare how much room the probe
has on either side of each opening at three lengths.
[A window, a throat and a mouth](section_roles.md) tests which
landmark a minimum area selects when the sampling grid moves.
[Shared chamber volume](cut_membership.md) follows the space that
changes hands when two windows move and every arm keeps its exit.
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

The [terminal incidence study](../unequal_arm_junction/incidence_gate.md#stagger-the-chamber-closures)
compares the direct attachments and disputed volumes in both chamber variants.

```{toctree}
:hidden:

protocol
inspect
local_windows
section_roles
```

# Finding an oblique separator from DFND

The [displaced separator study](displaced_separator.md) searched a family
of parallel vertical planes. Here we move each atom in the central wall
column sideways by an amount proportional to its transverse coordinate.
The surrounding atoms, hull, basin witnesses and probe are unchanged.
The search must recover both the orientation and position of the wall.

## What the detector finds

The detector proposes planes from pairs of atoms with positive wall area
in the native DFND result and from the bisector of the two basin
witnesses. It follows the gaps in each plane as a horizontal cut rises.
A candidate must show a complete closure between two open bands, with
the gaps and basin witnesses agreeing with the native sectional pieces
at the sampled heights.

| Control | Planes tried | Result |
| --- | ---: | --- |
| Oblique column | 30 | One verified plane with normal `(4, 1)` in the horizontal plane, 14.04° from the x-axis. It crosses that axis at 0.9375 Å. Two proposals remain unresolved. |
| Displaced axial column | 32 | One verified plane perpendicular to the x-axis at 0.9375 Å. One proposal remains unresolved. |
| [Detached wall banks](interior_only.md) | 45 | No candidate shows a reclosure. An interior route still connects the basin witnesses. |

The verified oblique plane reproduces the three wall events obtained
from independent sphere-section calculations.

| Event | Height (Å) |
| --- | ---: |
| The northern passage opens | 2.923500 |
| The overhang closes the last northern gap | 2.968452 |
| The southern passage opens | 3.062579 |

The independent volumetric check agrees with DFND at all five registered
slabs. At 3.046875 Å the section is separated, while the volume below
that height is connected through the lower aperture. Python and Rust
clipping give the same recorded observations on the SciPy/Qhull mesh.
The search covers a finite set of vertical planes proposed by the wall
atoms for these basin witnesses.

{download}`Input settings <oblique_separator_input_v1.json>` ·
{download}`Independent reference <oblique_separator_reference_v1.json.gz>` ·
{download}`Recorded observations <oblique_separator_observations_v1.json.gz>` ·
[Study protocol](oblique_separator_protocol.md).

## Moving the basin witnesses

To check whether the wall estimate depends on the original alignment,
we move the witnesses while keeping the atoms and probe fixed. One
pair has a rising line between the basins, another has a falling line,
and a third stays within one basin. Each pair supplies its own
bisector to the search.

| Witness pair | Planes tried | Result |
| --- | ---: | --- |
| Opposite basins, rising line | 35 | Recovers the same oblique wall and its three aperture events. Two alternatives remain unresolved. |
| Opposite basins, falling line | 33 | Recovers the same wall and events. Two alternatives remain unresolved. |
| Same basin | 3 | All proposals lack a reclosure. The two witnesses stay connected in all five sampled sections. |

Reversing the rising pair preserves the proposals, scores and wall
estimate. The exact power-cell checks agree with DFND on all 15
pair-and-slab queries. The volume below the closed section connects
both witnesses of every pair. The original basin locations and these
new positions provide evidence for this particular wall and window.

{download}`Witness coordinates <oblique_anchor_input_v1.json>` ·
{download}`Independent queries <oblique_anchor_reference_v1.json.gz>` ·
{download}`Recorded search <oblique_anchor_observations_v1.json.gz>` ·
[Witness transfer protocol](oblique_anchor_protocol.md).

```{toctree}
:hidden:

oblique_separator_protocol
oblique_anchor_protocol
```

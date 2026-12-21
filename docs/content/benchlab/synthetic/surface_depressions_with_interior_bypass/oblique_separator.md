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

```{toctree}
:hidden:

oblique_separator_protocol
```

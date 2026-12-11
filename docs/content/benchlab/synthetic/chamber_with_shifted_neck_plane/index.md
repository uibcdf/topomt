# A chamber with a shifted neck plane

In the [adjacent-neck channel](../chamber_with_adjacent_necks/index.md),
the east window of the chamber sits at 2.5 Å from the center. Here the
entire atomic layer containing that window moves out by **0.234375 Å**.
The window moves to **2.734375 Å**. The narrower downstream neck stays
at 5 Å. The 108 atoms retain their radii and source identities. The
atomic-center hull remains the same box.

## Recover a minimum between sampled planes

The [registered refinement](../chamber_with_adjacent_necks/refinement_protocol.md)
starts with a low sample or an overlapping pair between higher flanking
samples. At a given radius, atoms project onto a transverse square as
blocked disks. Over a slab, the closest axial approach of each atom
gives the largest disk it can produce anywhere in that slab. A common
free point outside all those disks excludes the whole slab from the
search for a minimum. Subdividing the remaining slabs encloses every
minimizer within the flanks, without a smoothness assumption.

In the reserved shifted geometry, all three station grids enclose the
east chamber window in **2.71484375–2.75390625 Å**. The exact geometric
reference is 2.734375 Å. The enclosure is 0.0390625 Å wide, one eighth
of the original sampling step. The number of added midpoint tests was
at most nine per constriction.

| System | Certified physical minima per grid | Station grids | Position enclosures containing the reference |
| --- | ---: | ---: | ---: |
| Separated necks | 7 | 3 | 21 of 21 |
| Adjacent necks | 7 | 3 | 21 of 21 |
| Shifted neck plane | 7 | 3 | 21 of 21 |

The independent checks prove the location of the minimum within the
local search interval. For the shifted east window, the four expanded
wall atoms cover the entire sleeve at the contact radius of 1.25 Å.
The axial line is strictly freer on either side. The translated layer
also moves one wall atom within each north and south section. Their
reference checks enclose the lateral maximizer and show that the
clearance there grows away from each neck plane. This establishes the
locations with radius bounds for those two sections.

## The same chamber remains accessible

At the 0.9375 Å probe exact paths connect the center to the four
mouths. The all-atom verifier finds one four-window chamber in the
registered box and one four-mouth component in the full hull. The
strict Python DFN finds 80 local regions in that component.
`Topography` shows one `Channel` and four `Mouth` children.

Locating these constrictions establishes where to measure the chamber
relative to the arm. The [arm-width comparison](../chamber_with_adjacent_necks/sustained_width.md)
tests whether an axially sustained width distinguishes the two east
boundary controls.

[Inspect the position enclosures in Jupyter](inspect.ipynb).
{download}`Exact model <model_v1.json>` ·
{download}`Refined position enclosures <refinement_v1.json.gz>` ·
{download}`Independent position and topology checks <reference_v1.json.gz>`

Re-run the local refinement and independent checks from the repository root.

```sh
python -m devtools.benchlab.chamber_minimum_refinement refinement.json.gz
python -m devtools.benchlab.chamber_minimum_reference refinement.json.gz reference.json.gz
```

```{toctree}
:hidden:

inspect
```

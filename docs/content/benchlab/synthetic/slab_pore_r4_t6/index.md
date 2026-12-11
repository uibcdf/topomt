# Through-pore in a sampled slab

Can a probe cross the two faces of a sampled atomic slab through a
single pore? This unit uses the original 66-argon catalogue input
`slab_pore_r4_t6.pdb`, with atomic radii of 1.88 Å. The [protocol](protocol.md)
fixes the 1.4 Å probe and tests the segment obtained by intersecting
the vertical axis through the pore with the atomic-center hull.
The full reference inventory distinguishes the through-pore from
other shapes along the slab.

{download}`Original catalogue PDB <../../../../../topomt/data/synthetic/slab_pore_r4_t6.pdb>`

## Checked passage and public features

At 1.4 Å the complete axial segment is free. The independent
all-atom reference finds one finite component with two hull
openings. The midpoint and both endpoints share that component.
Each endpoint belongs to a different opening.

The Python and Rust strict results agree and contain 30 local
regions in one wet component. All native witnesses match the
independently checked hull component and its two openings.
`Topography` registers one `Channel` with two child `Mouth`
features. The midpoint belongs to that channel.

{download}`Independent reference <reference_v1.json.gz>` · {download}`Frozen DFND observation <dfnd_v1.json.gz>`

[Inspect the coordinates and recorded results in Jupyter](inspect.ipynb).

```{toctree}
:hidden:

protocol
inspect
```

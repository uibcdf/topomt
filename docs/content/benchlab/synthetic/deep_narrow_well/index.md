# Deep narrow well

Can DFND follow one blind pocket through the depth of a narrow opening?
This frozen catalog input has 200 argon atoms. Its generator bores a well
with nominal radius 3 Å and depth 14 Å into a sampled block. The study uses
the original {download}`PDB <../../../../../topomt/data/synthetic/pathological_deep_narrow_well.pdb>`,
a 1.88 Å argon radius and a 1.4 Å probe.

## Independent reference

Within the convex hull of the atomic centers, the probe center can occupy
one connected region. That region meets the upper hull in one connected
opening. On the line $x=y=-0.25$ Å, the lower hull point is blocked. The
point at $z=7$ Å connects to the upper hull by a certified free segment.

The independent checker enumerates the free parts of the complete power
partition of the hull. It checks all source spheres, so the axial segment
is a path witness and the region and opening counts come from the complete
partition. The [system notebook](system.ipynb) shows the longitudinal
section and the endpoints. The {download}`reference summary <reference_v1.json>`
binds the results to the exact received geometry.

## DFND receiving

The strict `shared_faces` query returns one `Pocket` with one `Mouth`.
All 48 local region witnesses and the upper hull-face witness belong to
the independently checked region and opening. The
[DFND notebook](dfnd.ipynb) follows that opening into the public object.

The five stacked pockets in the historical catalog describe the earlier
query on this input. The current result concerns connectivity at 1.4 Å
within the stated hull. Volume and aperture area have separate validation.

```{toctree}
:hidden:

system
dfnd
```

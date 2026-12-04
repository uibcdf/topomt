# Long pore through a slab

Can DFND follow a narrow passage from one end of a block to the other?
This frozen catalog input has 160 argon atoms. Its generator bores a pore
of nominal radius 3 Å through a slab of nominal thickness 14 Å. The study
uses the original {download}`PDB <../../../../../topomt/data/synthetic/pathological_long_pore.pdb>`,
a 1.88 Å argon radius and a 1.4 Å probe.

## Independent reference

The checker finds one connected probe-center region inside the convex hull
of the atomic centers, with two separate openings on opposite ends. On the
line $x=y=-0.25$ Å, the probe center can travel from the lower hull to the
upper hull in one straight segment. All atomic spheres enter the clearance
test and the complete power partition used to count regions and openings.

The [system notebook](system.ipynb) shows the channel in longitudinal
section. The {download}`reference summary <reference_v1.json>` records the
endpoints and identifies the two sets of hull faces.

## DFND receiving

The strict `shared_faces` query produces one `Channel` with two `Mouth`
children. All 70 local region witnesses belong to the certified region.
The four hull-face witnesses form two groups, with two supporting faces
on each end. The [DFND notebook](dfnd.ipynb) traces those groups to the
public mouths.

The earlier query reported two separate pockets on this input. The present
comparison qualifies the through-connection at 1.4 Å on the stated hull.
Channel volume and aperture areas require separate measurements.

```{toctree}
:hidden:

system
dfnd
```

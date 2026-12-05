# Catalog U-shaped cut

The original catalog generator aimed to carve a U-shaped passage with two
upper openings. The frozen input has 178 argon atoms of radius 1.88 Å. The
study checks the geometry it actually produces at 1.4 Å.
{download}`Frozen catalog PDB <../../../../../topomt/data/synthetic/pathological_u_channel.pdb>`.

The complete center-hull reference finds **two free regions and one
opening**. Both tested upper endpoints are blocked. The one opening is at
the base, in the hull face supported by PDB atom serials 56, 154 and 174.
The left interior point and the central bridge point share the region
that reaches that opening. The other free region is enclosed.

DFND returns one `Pocket`, its `Mouth` and one `Void`. The
[system notebook](system.ipynb) places the blocked upper endpoints on the
input and the [DFND notebook](dfnd.ipynb) checks the region and mouth
ownership. The [open U-shaped channel](../open_u_channel/index.md) supplies
the positive control with two mouths on the same upper face.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

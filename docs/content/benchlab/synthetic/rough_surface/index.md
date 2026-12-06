# Rough surface and lattice interstices

Which free regions in a rough slab come from its surface and which lie within the sampled solid? The 75-argon PDB contains a rough top layer and two flat backing layers spaced 4.4 Å apart.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/rough_surface.pdb>`.

The reference enumerates all free regions in the center hull. Sixteen points at z = −6.6 Å sample the gaps between the flat layers. Eight points at z = −2.2 Å and an upper hull point sample the side with the rough top layer.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 36 | 8 | 28 `Void`, 8 `Pocket`, 8 `Mouth` |
| 2.2 | 0 | 0 | Empty |

At 1.4 Å the reference finds 28 enclosed regions and eight `Pocket` regions. Each of the 16 points between the two flat layers belongs to a different enclosed region. At 2.2 Å the entire hull is excluded.

The [system notebook](system.ipynb) shows the reference geometry. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

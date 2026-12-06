# Three-block junction

Which blocks line the accessible region where three solid bodies meet? The frozen PDB comes from three sampled blocks arranged at 120° around a central cut. It contains 176 argon atoms.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/three_body_junction.pdb>`.

The independent reference follows the center and five hull access directions. The original generator is replayed to bind each atom to its source block. Starting from a verified free vertex in the center region, a segment toward its nearest atom meets that atom's expanded sphere. The nearest-cell inequalities certify that the contact is on an accessible part of the wall.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 2 | 11 | 1 `Pocket`, 1 `Channel`, 11 `Mouth` |
| 2.2 | 3 | 3 | 3 `Pocket`, 3 `Mouth` |

At 1.4 Å the center region reaches ten openings, including the upper and northeast contacts. The southeast hull point belongs to a separate pocket. At 2.2 Å the center region retains its upper opening. The northeast hull point belongs to another pocket and the entire partition contains three pockets.

At both radii, the reference certifies a wall contact from each of the three source blocks on the region containing the center. The figure projects the contact coordinates and the reference retains the exact segment data.

The [system notebook](system.ipynb) shows the reference geometry. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

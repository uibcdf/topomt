# Thin tube with a 2.0 Å nominal radius

Does a very small probe have a through-path in the narrowest tube of the radius series? Six rings of four argon atoms sample a nominal 2.0 Å radius and 16 Å length.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_thin_tube_r20.pdb>`.

The straight center axis intersects the atomic balls even in the zero-probe limit. The four probe radii test for off-axis access, residual enclosed space and complete exclusion. The reference distinguishes end faces, which use atoms from only a terminal ring, from the rest of the hull.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 0.05 | 3 | 21 | 3 `Channel`, 21 `Mouth` |
| 0.4 | 5 | 0 | 5 `Void` |
| 0.7 | 0 | 0 | Empty |
| 1.4 | 0 | 0 | Empty |

At 0.05 Å three regions contact the hull. Their opening counts are eight, eight and five. Twenty openings lie on the side faces and one is on the lower end. The upper terminal faces have no opening. At 0.4 Å the five remaining regions are enclosed. The 0.7 and 1.4 Å probes are excluded throughout the hull.

Both backends keep all 79 full-dimensional tetrahedra and their dry adjacency when the hull is fully excluded.

The [system notebook](system.ipynb) shows the geometry and reference checks. The [DFND notebook](dfnd.ipynb) replays the native and public comparisons.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

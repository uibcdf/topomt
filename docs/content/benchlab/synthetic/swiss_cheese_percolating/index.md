# Percolating cavities

Do the chambers of a perforated atomic block remain connected as the probe grows? The frozen input uses 152 argon atoms with radius 1.88 Å. Its nominal spherical cuts have radius 4.5 Å on a lattice with 7 Å spacing.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/swiss_cheese_percolating.pdb>`.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 1 | 92 | 1 `Channel`, 92 `Mouth` |
| 2.2 | 1 | 6 | 1 `Channel`, 6 `Mouth` |

The checker locates all 27 nominal chamber centers in one strictly free region at both radii. The region meets the hull at 92 distinct openings at 1.4 Å. At 2.2 Å only six openings survive, and the entire interior network still communicates.

DFND assigns every opening to the same parent at each probe. The family label follows how the connected region meets the boundary.

The [system notebook](system.ipynb) shows the reference geometry. The [DFND notebook](dfnd.ipynb) checks native and public receiving for both backends.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

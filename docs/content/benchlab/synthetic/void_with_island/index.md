# Cavity with a solid island

Can a probe move around a solid inclusion inside a cavity? The frozen input has 131 argon atoms, sampled from an outer shell of radius 11 Å and an interior cluster of radius 3 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/void_with_island.pdb>`.

The reference checks the center of the island and two points at x = ±7 Å on opposite sides. It certifies straight-segment clearance, the existence of a detour and the complete partition of the center hull. This hull has 244 supporting planes. Its proof used a case-specific work budget with the same exact predicates.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 1 | 0 | 1 `Void` |
| 2.2 | 1 | 0 | 1 `Void` |

At 1.4 Å the island obstructs the chord between the two sides. The independent checker connects the same endpoints by a 20-segment path around the obstruction, in one region with no hull openings.

At 2.2 Å all three selected positions are blocked. The complete partition still finds one enclosed region, marked by its independent representative.

The [shape study](shape.md) checks a different position, the centroid
of the allowed probe centers. Both probes collide there. Compare the two
sections and inspect the separate free witness at each radius.

The [system notebook](system.ipynb) shows the independent geometry. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
shape
```

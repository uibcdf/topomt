# Thin tube with a 3.0 Å nominal radius

How does the 3.0 Å tube lose through-access as the probe grows? The 16 Å tube has six rings of six argon atoms.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_thin_tube_r30.pdb>`.

The independently calculated clearance of the end-to-end axis limits a straight path to probes below about 0.91794 Å under strict contact. The full reference also checks for paths outside that axis and for enclosed regions.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 0.4 | 1 | 2 | 1 `Channel`, 2 `Mouth` |
| 0.7 | 1 | 2 | 1 `Channel`, 2 `Mouth` |
| 1.4 | 3 | 0 | 3 `Void` |

The axial route connects the two end openings at 0.4 and 0.7 Å. At 1.4 Å the axis is obstructed and the whole-hull reference finds three enclosed regions. Those regions have no route to the side or either end of the hull.

The public result follows the connected regions. The 1.4 Å probe gives three physical `Void` features on this frozen geometry.

The [system notebook](system.ipynb) shows the geometry and reference checks. The [DFND notebook](dfnd.ipynb) replays the native and public comparisons.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

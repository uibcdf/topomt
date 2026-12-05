# Argon cube

How close to geometric closure can DFND still resolve a cavity? Eight argon centers form the vertices of a cube with half-side 1.894 Å. Each atom has a van der Waals radius of 1.88 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/argon_cube.pdb>`.

Let $a$ be the half-side, $r$ the atom radius and $p$ the probe radius. The squared distance from a point inside the cube to its nearest center is $\sum_i(a-|x_i|)^2$. It increases along the segment to the origin, so every free point reaches the center. The maximum is $3a^2$ at the origin and $2a^2$ on the hull. The enclosed cavity exists exactly when $3a^2>(r+p)^2$ for probes that cover the hull. The independent checker also verifies the full free-space partition at each radius.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.3 | 1 | 0 | 1 `Void` |
| 1.4 | 1 | 0 | 1 `Void` |
| 1.4005 | 1 | 0 | 1 `Void` |
| 1.4006 | 0 | 0 | Empty |

The coordinates in the frozen PDB put the closure radius at about 1.400504 Å. The 1.4005 and 1.4006 Å probes bracket it. At 1.4005 Å the exact center margin is still positive. At 1.4006 Å the whole hull is excluded.

The [system notebook](system.ipynb) shows the independent geometry. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

# Thin tube with a 3.5 Å nominal radius

Does the widest of the four narrow tubes retain its passage at 1.4 Å? Six rings of seven argon atoms sample a nominal nominal radius of 3.5 Å and length of 16 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/thin_tube_r35.pdb>`.

The smallest axial clearance is about 1.42394 Å. This places the 1.4 Å probe close to obstruction of the axis. The exact reference inventories openings and enclosed regions on both sides of that clearance.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 0.4 | 1 | 4 | 1 `Channel`, 4 `Mouth` |
| 0.7 | 1 | 2 | 1 `Channel`, 2 `Mouth` |
| 1.4 | 1 | 2 | 1 `Channel`, 2 `Mouth` |
| 1.7 | 4 | 0 | 4 `Void` |

At 0.4 Å one region touches both ends and two side openings. At 0.7 and 1.4 Å the same end-to-end axis is clear and the two end openings remain. At 1.7 Å the midpoint is still free, the axis is obstructed and all four surviving regions are enclosed.

The 0.4 Å result is one `Channel` with four `Mouth` children. Its two end mouths survive at 0.7 and 1.4 Å. At 1.7 Å the four `Void` features include the component that contains the midpoint.

The [system notebook](system.ipynb) shows the geometry and reference checks. The [DFND notebook](dfnd.ipynb) replays the native and public comparisons.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

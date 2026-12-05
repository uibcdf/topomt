# Parallel plates

How does probe size change the connectivity between two sampled plates? This frozen model contains 98 argon atoms with radius 1.88 Å. The sampled layers lie near z = −2 and z = 3 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_parallel_plates.pdb>`.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 0.3 | 3 | 65 | 2 `Pocket`, 1 `Channel`, 65 `Mouth` |
| 1.4 | 21 | 0 | 21 `Void` |

At 0.3 Å every atom center is more than 2.20 Å from the plane at z = 0.5 Å. The expanded radius is 2.18 Å, so the section of that plane inside the hull is free. Two checked traversals cross the gap. Their four boundary endpoints belong to one continuous perimeter opening. The middle region has 63 openings in total. Two other regions have one each.

At 1.4 Å the complete reference certifies 21 enclosed regions between the sampled layers. All five named points on the midplane are blocked. The historical description of the frozen input as an open slot assumed continuous walls.

The [system notebook](system.ipynb) shows the reference geometry. The [DFND notebook](dfnd.ipynb) checks native and public receiving for both backends.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

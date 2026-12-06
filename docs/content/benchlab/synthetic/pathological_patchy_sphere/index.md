# Shell with uneven wall sampling

Which openings belong to a single interior when one hemisphere has fewer atoms? The frozen input has 98 argon atoms sampled on a nominal 10 Å sphere. The positive-y hemisphere lost 60% of its original sites.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_patchy_sphere.pdb>`.

An independent certificate enumerates the complete set of hull openings. The two polar segments test direct access from the center. Across probe radii, the hull and atomic geometry are identical. The free set at 2.2 Å is contained in the free set at 1.4 Å, and each surviving hull plane identifies a unique smaller-probe opening.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 1 | 7 | 1 `Channel`, 7 `Mouth` |
| 2.2 | 1 | 4 | 1 `Channel`, 4 `Mouth` |

At 1.4 Å the interior region reaches seven openings. At 2.2 Å it reaches four. All opening representatives at both probes lie in the positive-y hemisphere. The two polar segments are blocked at both radii.

Four of the seven smaller-probe openings close entirely. Of the three that retain free area, one splits into two at the larger radius. The corresponding identifiers are recorded in the reference summary.

The [system notebook](system.ipynb) shows the exact reference observations. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

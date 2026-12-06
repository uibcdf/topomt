# Concentric shells

How does increasing the probe affect the core and the gap between two nested walls? The 251 argon atoms sample concentric shells of nominal radii 7 and 14 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/nested_spheres.pdb>`.

The all-atom reference checks the origin and six points at distance 10.5 Å along the coordinate axes. The exact 398-face center hull uses a dedicated work budget. With a common atomic radius, both profiles share the same power-cell vertices. Matching their exact coordinates traces each larger-probe region to its smaller-probe parent.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 2 | 0 | 2 `Void` |
| 2.2 | 70 | 0 | 70 `Void` |

At 1.4 Å the core and the space between the shells form two enclosed regions. All six gap points belong to the same region, separate from the core.

At 2.2 Å the core remains connected and the formerly connected gap splits into 69 enclosed regions. The six selected gap positions are all blocked. Every larger-probe vertex is matched to its smaller-probe region, which establishes the lineage independently of the radial positions in the figure.

The [system notebook](system.ipynb) shows the exact reference observations. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

# Argon lattice slab

Can a probe occupy enclosed gaps in a sampled slab? The frozen catalog
structure has 72 argon atoms in two layers of a 4 Å cubic lattice. The
perturbation of every center is less than 0.27 Å. The atom radius is 1.88 Å.
{download}`Frozen catalog PDB <../../../../../topomt/data/synthetic/pathological_flat_slab.pdb>`.

| Probe radius (Å) | Free regions in the center hull | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 25 | 0 | 25 `Void` features |
| 2.2 | 0 | 0 | Entire dry graph retained |

At 1.4 Å the expanded balls have radius 3.28 Å. Every point on a square
lattice-cell face is within $2\sqrt{2}$ Å of a nominal corner. An atom is
less than 0.27 Å from that corner, so the six faces of each cell are covered.
Twenty-one nominal cell centers are strictly free. The complete reference
finds a free region in each of the 25 cells, including the four whose free
points lie away from the nominal center. All 25 regions are enclosed.

At 2.2 Å the expanded radius is 4.08 Å. A point of the actual hull lies
within 0.27 Å of the nominal block by convex combination. The closest
nominal lattice corner is at most $2\sqrt{3}$ Å away in that block, and
its atom contributes at most another 0.27 Å of displacement. The bound
$2\sqrt{3}+0.54 < 4.08$ proves complete coverage.

The [system notebook](system.ipynb) shows the 25 verified representatives.
The [DFND notebook](dfnd.ipynb) follows every native region into its
independently assigned cell at 1.4 Å and verifies the 367 dry tetrahedra
and their adjacencies at 2.2 Å. The historical catalog describes the gaps
as spurious. Here the exact atomic model establishes the sampling origin
of those enclosed regions. {download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```

# Three cubic faces with displaced atoms

Does moving the sites of an open cubic lattice change the regions, openings or public topology labels? The 61 centers come from the [regular lattice](../pathological_perfect_cube/index.md), with a frozen Gaussian displacement of scale 0.1 Å per coordinate.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_jittered_cube.pdb>`.

The reference rebuilds the hull for the displaced centers. Both probes check the three sampled faces and the exposed sides. The checked vertices of each opening identify its corresponding nominal lattice window.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 0.4 | 1 | 49 | 1 `Channel`, 49 `Mouth` |
| 1.4 | 1 | 1 | 1 `Pocket`, 1 `Mouth` |

At 0.4 Å every one of the 48 nominal windows still contains a separate opening. One square center projected onto the displaced hull is covered, with available space elsewhere in that window. The open sides share a further opening in the same region. At 1.4 Å all sampled windows close and the opening on the exposed sides survives.

The small-probe component has 19 nonpermeable boundary carrier faces. It becomes one `Channel` with 49 `Mouth` children under the current catalog rule. The regular lattice gives a `Percolating` with the same independently matched region and opening incidence. At 1.4 Å both lattices give one `Pocket` with one `Mouth`.

The [system notebook](system.ipynb) shows the geometry and reference checks. The [DFND notebook](dfnd.ipynb) replays the native and public comparisons.
{download}`Reference summary <reference_v1.json>`.

At 0.4 Å the same seven stations used in the regular lattice have a direct
upward exit. The transverse rays reach one distinct opening within 6 Å.
The [paired wall measurements](../local_exits_and_walls.md) locate these
paths alongside the 49 openings of the full component.

The [area comparison and window maps](lattice_exposure.md) show how
the shared exit accounts for 97.30% of the open area at 0.4 Å.
The [dry component study](dry_banks.md) traces two thin groups of
tetrahedra back to straight rows of atoms in the regular lattice.

```{toctree}
:hidden:

system
dfnd
lattice_exposure
dry_banks
```

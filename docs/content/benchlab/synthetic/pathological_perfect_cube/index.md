# Three cubic faces on a regular lattice

How does a regular lattice reconcile many free hull windows with the exposed-region catalog rule? The 61-argon sample places sites on the three negative-coordinate faces of a nominal cube. The lattice runs from −8 to 6 Å with 3.5 Å spacing. The three positive sides have no interior lattice sites.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_perfect_cube.pdb>`.

For a block with spheres throughout the interior and on all six sides,
see the [simple cubic lattice](../simple_cubic_lattice/index.md).

The center of a square on a sampled face is about 2.475 Å from its four corner centers. An expanded atomic radius of 2.28 Å leaves a free window. A radius of 3.28 Å covers the square. The independent reference checks all three sampled faces, the open sides and connectivity throughout the hull.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 0.4 | 1 | 49 | 1 `Percolating` |
| 1.4 | 1 | 1 | 1 `Pocket`, 1 `Mouth` |

The 0.4 Å probe has one connected region and 49 openings. Sixteen distinct windows lie on each sampled face. Three positive-axis rays reach the same additional opening. At 1.4 Å the 48 lattice windows are covered. The three positive rays still reach one shared opening.

At 0.4 Å the raw DFN matches the 49 openings. Its resident component has zero native nonpermeable boundary carrier faces, so `Topography` exposes a `Percolating` with zero `Mouth` children. At 1.4 Å both backends produce one `Pocket` and one `Mouth`. The [displaced lattice](../pathological_jittered_cube/index.md) supplies the paired check.

The [system notebook](system.ipynb) shows the geometry and reference checks. The [DFND notebook](dfnd.ipynb) replays the native and public comparisons.
{download}`Reference summary <reference_v1.json>`.

At 0.4 Å the upward path reaches an opening from all seven stations on the
central transect. Within 6 Å, the twelve cross-sectional directions reach
five distinct openings along it. [Compare the same transect in the displaced lattice](../local_exits_and_walls.md).

The [paired area study](../pathological_jittered_cube/lattice_exposure.md)
finds 691.36 Å² of atom-facing wall at 0.4 Å and compares each
physical window with its counterpart after displacement.
The [dry graph comparison](../pathological_jittered_cube/dry_banks.md)
explains how the atoms can exclude 877.71 Å³ without a single fully
dry tetrahedron at this probe radius.

```{toctree}
:hidden:

system
dfnd
```

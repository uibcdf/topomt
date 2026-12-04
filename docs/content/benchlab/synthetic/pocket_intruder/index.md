# An atom at a pocket mouth

Can one atom close a pocket while the probe still fits inside? The starting
wall contains 81 argon atoms sampled on a sphere.
The second input retains all 81 centers and radii and adds one argon atom at
the opening, outside the original center hull. Both inputs use a 1.4 Å
probe, with radius 1.88 Å for every argon atom.

| Input | Free regions in the center hull | Connected hull openings | Public DFND |
| --- | ---: | ---: | --- |
| Open wall | 1 | 1 | `Pocket` with one `Mouth` |
| Wall with the added atom | 1 | 0 | `Void` |

## Establishing access and enclosure

The [system notebook](system.ipynb) shows a section through an all-atom escape
ray. The probe center can move from the origin to the exterior in the open
wall. With the additional atom, the entire boundary of the center hull is
covered by the expanded balls. This certifies enclosure along every possible
route from the interior.

The reference also counts the regions. It covers an outer layer of each
hull with exact ball inequalities and certifies connectivity in the three
remaining sectors of the open wall with the independent power-cell checker.
Every free point in either hull can reach the origin. In the open wall,
the free parts of the triangles supported by PDB serials (1, 2, 3) and
(2, 3, 5) meet along the shared edge. Together they give one opening.

The inputs and checked geometry are available as {download}`open PDB <../../../../../topomt/data/synthetic/pocket_intruder_open.pdb>`,
{download}`sealed PDB <../../../../../topomt/data/synthetic/pocket_intruder_sealed.pdb>` and
{download}`exact reference bundle v1 <artifacts/reference_v1.zip>`.
The [notebook](system.ipynb) replays the bundle from the checkout.

## Following the opening into Topography

The [DFND notebook](dfnd.ipynb) checks the received centers and radii and
runs `shared_faces` with `min_size=0`. All 39 region witnesses in the open
wall and all 37 in the sealed wall lie in their independently certified
regions. The open case has two hull-face witnesses. Their patches belong
to the same `Mouth`, whose parent is the `Pocket`. The sealed `Void` has
zero hull openings. Both the Python and Rust backends pass these checks.

The study tests connectivity and mouth ownership for one probe radius.
Aperture area and probe-center volume are separate geometric observables.

```{toctree}
:hidden:

system
dfnd
```

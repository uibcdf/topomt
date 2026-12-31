# Surface groove

Can a probe travel along a shallow trench and exit across its upper boundary? The 240-argon lattice samples a slab with a nominal 24 Å long cylindrical cut, 6 Å in radius and depth.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/surface_groove.pdb>`.

Two test positions span 16 Å along the trench at y = 0 and z = 5.5 Å. A third test checks upward access from the midpoint to the center hull at z = 6 Å. The independent certificate also counts all regions and connected openings in the hull.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 1 | 1 | 1 `Pocket`, 1 `Mouth` |
| 2.2 | 1 | 1 | 1 `Pocket`, 1 `Mouth` |

At both probe radii the two longitudinal segments and the upward segment are clear. The endpoints and the upper opening all belong to one connected region with a single hull opening.

The entire region at 2.2 Å already has an exit. Following it to 1.4 Å
therefore gives **exactly zero** volume that previously fitted but has just
gained access to a mouth. Any extra reachable volume comes from positions
that now fit the smaller probe. The [opened shell](../shell_with_opening/access_volumes.ipynb)
provides the complementary case, where an enclosed chamber gains an exit.

The construction gives the trench its elongated shape. The strict `Pocket` family describes the incidence of its single `Mouth`.

The probe can also protrude into dry tetrahedra. At 1.4 Å it reaches
14 of 74 wet–dry polygons from the neighboring wet regions. One of
the 14 is reached from two regions. At 2.2 Å it reaches 28 of 46.
The set of polygons changes with the probe. [Inspect a placement](../../../user/reading_topography.md#can-the-probe-reach-beyond-a-blocked-face)
to see which region contributes. These counts give no area fraction.

Allow the center to move [through the whole pocket](../../../user/reading_topography.md#what-changes-if-the-center-moves-through-the-whole-pocket).
It can reach eight additional polygons at 1.4 Å and two at 2.2 Å,
bringing the totals to **22 of 74** and **30 of 46**. On 13 and 27
polygons respectively, a placement in the neighboring tetrahedron
and another farther afield cover a common patch. Each of those
polygons counts once.

How much area would a local calculation miss? The
[whole-pocket measurement](../../../user/reading_topography.md#how-much-surface-would-a-local-calculation-miss)
uses triangle depth 12, source depth 0 and selective refinement to 17.
The last column measures coverage available only from other tetrahedra.

| Probe | All incident shores | Covered area | Missed by local placements |
| --- | ---: | ---: | ---: |
| 1.4 Å | 522.05 Å² | 65.49–82.32 Å² | 15.24–28.00 Å² |
| 2.2 Å | 452.97 Å² | 166.40–181.62 Å² | 14.06–30.48 Å² |

At 1.4 Å at least 13.46 Å² of the extra area lies on the 14 polygons
already reached locally. The two rows use different sets of shores.
The change in covered area is a comparison of those two inventories.

At 2.2 Å, examine the triangle defined by atoms 109, 113 and 127
(zero-based PDB input order). Of its 13.5 Å², the probe covers
**8.02–8.17 Å²**. The part reached from both groups of centers spans
**6.97–7.10 Å²**. [Reproduce the calculation](../../../user/reading_topography.md#how-much-surface-does-the-probe-cover)
with 14 levels of triangle refinement and two levels of center refinement.

The dry tetrahedron behind that triangle adds atom 111. The
[same probe](../../../user/reading_topography.md#how-far-does-the-probe-enter-a-dry-cell)
sweeps **7.59–7.79 Å³** of its 13.5 Å³ volume at target depth 12 and
source depth 2. The probe center stays outside the cell throughout.

Across all **704 dry cells**, the 2.2 Å probe reaches 44 from this
pocket. Of these, 23 share no shore with it. Conversely, 16 cells
with a shore receive zero. The [past-beach volume](../../../user/reading_topography.md#how-much-would-we-miss-by-looking-only-at-neighboring-cells)
is **163.14–178.98 Å³**. Counting only neighbors would miss
46.22–52.56 Å³ on this mesh.

The [shape and wall comparison](opening_shape.md) measures how far
the opening extends along the groove. The [notebook](inspect_shape.ipynb)
compares that distribution with the shallow well and narrow tube.

How much of the groove offers a direct exit? Across the middle 16 × 4 Å
footprint, every fitting center between the middle layer and the top can
escape straight upwards at every probe radius from 1.4 to 2.2 Å. The
[tube and groove comparison](../local_exits_and_walls.md) shows the
continuous geometric proof and the seven DFND stations.

The [dry components and escape study](passage_banks.md) asks why the
groove has nine dry components by face even though the probe encounters
one connected excluded set. [Explore the contact graph](inspect_passage.ipynb).

The [whole-hull study](../blind_well_d6_r6/escape.md) extends escape to
every fitting center from 1.4 Å upwards, allowing paths in any direction.
The midpoint loses fit at about 2.942 Å.

Measure the spans along and across the trench at half of the
3.04054 Å central depth for a 1.4 Å probe. The center has 21.49771 Å
of travel along x and 3.49771 Å along y. The [two deeper cones](../surface_cleft/index.md)
have equal x and y spans at their respective half depths. All three
share the same public family and escape verdict. The
{download}`matched sections <sections_v1.json>` include the first
contact atoms and separate measurements on both numerical inputs.

The [open-volume study](open_volume_ancestry.md) follows the original
Pocket through three probe sizes and compares its surviving volume and
physical opening ancestry with the shallow well.

The [partly covered version](../partly_covered_groove/index.md)
adds a roof without moving the original atoms. It follows the
detour from below the roof to the surviving mouth.

The [system notebook](system.ipynb) shows the independent geometry. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
opening_shape
open_volume_ancestry
../open_depression_depth
passage_banks
```

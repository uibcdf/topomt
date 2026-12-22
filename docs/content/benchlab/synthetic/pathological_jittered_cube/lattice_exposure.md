# One broad exit and 48 small windows

How much does the probe see of the exterior when `Topography` reports
49 mouths? On these lattices, one opening accounts for **over 97% of
the open area**. The same observation holds when the public result
has no `Mouth` children.

At a probe radius of 0.4 Å the independent reference and DFND agree
on one connected region with the same 49 windows and exits in the
[regular](../pathological_perfect_cube/index.md) and [displaced](index.md)
structures. The grids of atoms occupy three sides of each lattice.
Each grid has 16 separate openings. The exposed sides meet in a
single broad opening.

| For the 0.4 Å probe | Regular | Displaced |
| --- | ---: | ---: |
| Parent reported by DFND | `Percolating` | `Channel` |
| Physical openings / registered `Mouth` children | 49 / 0 | 49 / 49 |
| Nonpermeable boundary faces in the mesh | 0 | 19 |
| Maximum depth in graph steps | 2 | 8 |
| Atom-facing wall (Å²) | 691.36 | 714.99 |
| Area of 48 small windows together (Å²) | 7.51 | 8.72 |
| Area of the one shared exit (Å²) | 309.52 | 314.26 |
| Shared exit as a fraction of all open area | 97.63% | 97.30% |
| Free volume (Å³) | 1408.95 | 1434.75 |
| Volume with a certified range of direct exits (Å³) | 574.67 | 591.82 |

## Why do the names differ?

The [current rule](../../../dfnd/classification.md) first checks
whether a resident component has zero nonpermeable boundary faces in
the tetrahedral mesh. The regular lattice meets this condition and
receives `Percolating`. The displaced one has 19 such faces. Its
multiple openings give `Channel`. Both structures have substantial
curved wall area where the probe touches an expanded atom. Even a
triangle with a tiny free window can be permeable.
The [dry graph study](dry_banks.md) finds that seven of the 19
closed boundary faces touch a fully dry tetrahedron.

Inspect [the parent's opening records](../public_projection_audit.md#depth-and-opening-ownership-across-features)
to recover every physical opening in either result. The
[notebook](inspect_lattice.ipynb) matches each one by position. For
example, on the displaced −x grid the center of square (4, 1),
projected onto the actual hull, is blocked. A nearby opening still
covers 0.0213 Å². It belongs to `CHA-1` and has child `MOU-33`.
On the regular lattice that square offers 0.1565 Å² on `PRC-1`.

## Where is the open area?

The three grids leave the positive corner of the nominal cube empty.
The regular hull cuts across that corner along a diagonal plane.
The displaced hull has 54 supporting planes. We use the same seven
directions to group the actual surface area on each hull. The last
four rows below all belong to **one opening**.

| Sector at 0.4 Å | Regular (Å²) | Displaced (Å²) |
| --- | ---: | ---: |
| −x grid | 2.505 | 2.777 |
| −y grid | 2.505 | 2.861 |
| −z grid | 2.505 | 3.086 |
| +x | 49.316 | 49.868 |
| +y | 49.316 | 50.070 |
| +z | 49.316 | 49.534 |
| Diagonal | 161.575 | 164.787 |

At 1.4 Å the 48 small windows close in each lattice. The shared
opening still spans the same four sectors and measures 237.25 Å²
and 241.77 Å² respectively. Both parents now read `Pocket` with
one `Mouth`. The open area measures positions where the probe center
can cross the hull. Predicting how often it will use an opening
requires a model of motion.

## A continuous range of ways out

Choose any interior position with all three coordinates at least
−4 Å. For every atom, at least one coordinate of its entire expanded
sphere lies below that cut. From the chosen position the probe can
move along **any direction that keeps all three coordinates constant
or increasing**. No atom can intercept it. The first hull crossing
leads to the shared exit. This argument covers a full eighth of the
directions at every such position, including positions away from the
[seven stations](../local_exits_and_walls.md).

That part of the hull occupies 40.79% and 41.25% of the free volume
at 0.4 Å. At 1.4 Å it stays clear as the total free volume shrinks
to 903.14 and 921.10 Å³. The shares rise to 63.63% and 64.25%.
Other positions may also admit direct escape.

The [two-ended tube](../surface_groove/opening_shape.md) has a stretch
with independently checked lateral enclosure between its exits. The
groove opens along its middle. On both lattices we can establish broad
exposure over part of the interior. These results leave open whether
a particular route elsewhere in either lattice has a confined stretch.
A reader looking for such a passage needs evidence along the route.

## Follow the same route across both lattices

Extend the line through the seven stations to the original hull on both
ends. At a probe radius of 0.4 Å the entire line is passable in both
lattices. Use a moving window one probe diameter wide to measure whether
the probe can escape to a lateral opening. The end facets come from the
actual hull of each case.

| Lattice | Route length (Å) | Confined entrance (Å) | Lateral escape (Å) | Unresolved transition (Å) |
| --- | ---: | ---: | ---: | ---: |
| Regular | 14.00 | 1.00 | 12.90 | 0.10 |
| Displaced | 14.27 | 1.09 | 13.08 | 0.10 |

Both routes start with a short confined stretch, followed by lateral
escape over most of the passage. Their transition bounds overlap when
measured from the respective entrances. The short entrance and the long
exposed stretch therefore describe both routes, even though the public
families differ. A single route supports a local characterization of each
lattice.

{download}`Through-route profiles <../artifacts/local_exits_v1/paired_lattice_route_coverage_v1.json.gz>`
includes the interval bounds, terminal facets, witnesses, and all 49
physical openings with their original patch and owner IDs in each case.

## Inspect the measurements

The [protocol](lattice_protocol.md) defines the predictions, supports
and arithmetic bounds. Save the {download}`notebook <inspect_lattice.ipynb>`
and the four archives in one directory. The notebook reads the saved
measurements and maps every small window.

| Lattice | Small probe | Larger probe |
| --- | --- | --- |
| Regular | {download}`0.4 Å <lattice_perfect_04_v1.json.gz>` | {download}`1.4 Å <lattice_perfect_14_v1.json.gz>` |
| Displaced | {download}`0.4 Å <lattice_jittered_04_v1.json.gz>` | {download}`1.4 Å <lattice_jittered_14_v1.json.gz>` |

```{toctree}
:hidden:

lattice_protocol
inspect_lattice
```

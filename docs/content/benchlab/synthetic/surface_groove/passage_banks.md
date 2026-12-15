# When is an obstacle part of a wall?

In the [narrow tube](../straight_tube_narrow_dense/index.md) a probe can
go around an atom and still have no way out through the side. In the
[surface groove](index.md) it can leave upwards all along the middle.
What can we tell from the dry components of the same DFN?

[Inspect the contacts and routes](inspect_passage.ipynb) · [Read the test protocol](passage_protocol.md)

## Keep the nodes, change the links

For each strict query, keep every full-dimensional tetrahedron where
the probe center cannot fit. Each is a **dry node**. Compare three ways
to group those nodes into connected components, including isolated nodes.

- **Face** is the DFND default. Neighbors share the same triangular
  face, identified by three atoms. Both sides are closed here.
- **Area** is a geometric check in this study. Start with face links.
  Where the two sides of a square use different diagonals, no pair
  shares a whole triangle. Add a link for each pair of opposing triangles
  whose intersection has positive area.
- **Edge** is the alternative DFND grouping by a shared pair of atoms.
  A line of contact suffices.

| Case | Probe (Å) | Dry nodes | Face | Area | Edge | Fully dry share of excluded volume |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Tube | 1.2 | 388 | 1 | 1 | 1 | 52.96% |
| Tube | 1.4 | 402 | 1 | 1 | 1 | 63.36% |
| Groove | 1.4 | 675 | 9 | 1 | 1 | 79.03% |
| Groove | 2.2 | 704 | 9 | 1 | 1 | 85.33% |

At 1.4 Å the groove has **nine dry components** by face.
The edge rule adds 386 pairs across those components. Of these, 164
share a surface across different triangulations. Those 164 contacts
already connect all nine. The diagram in the [notebook](inspect_passage.ipynb)
shows one pair of components, `DRY-8` and `DRY-9`, with a direct edge
contact and no direct surface contact. They remain connected by other
components when only surface contacts count.

At 2.2 Å the four smallest components each occupy about 0.61 probe
volumes. All four share surface with the largest component. Treating
each small component as a separate obstacle would lose that information.

The physical excluded set is the union of the probe-expanded atomic
balls inside the hull. It is connected in all four queries. Fully dry
tetrahedra account for only part of it. The rest lies in tetrahedra
that also have room for the probe somewhere inside. See the
[paired lattices](../pathological_jittered_cube/dry_banks.md) for a
case with a connected excluded set and zero dry nodes.

## Follow the probe

Choose seven positions along a verified route, every 1.5 Å from
−4.5 to +4.5 Å. For each of the 21 pairs, test the straight segment
against every expanded atom. At each position also look in twelve
transverse directions. A hit means meeting a wall before the hull.

| Case | Probe (Å) | Blocked segments | Ray hits | Continuous test over 11 Å |
| --- | ---: | ---: | ---: | --- |
| Tube | 1.2 | 0 / 21 | 84 / 84 | Four closed sides |
| Tube | 1.4 | 6 / 21 | 84 / 84 | Four closed sides |
| Groove | 1.4 | 0 / 21 | 49 / 84 | Upward exit at least 2 Å wide |
| Groove | 2.2 | 0 / 21 | 49 / 84 | Upward exit at least 1 Å wide |

**Try stations 0 and 2 in the tube at 1.4 Å.** Atom 32 obstructs
the straight segment. The verified bent route connects the same
endpoints. The chord from 0 to 6 is clear and offset from the nominal
axis, which atom 36 blocks. The need for a detour depends on where
the probe starts and ends.

The rays sample only a few directions. For a continuous test, extend
the interval by 1 Å at each end. A square prism 4 Å across encloses
the tube path inside the hull. Every triangular piece of its four
long sides lies inside an expanded atom. A probe on that path cannot
cross a side while staying in the interval. The route crosses both end faces.
The [hull test](../local_exits_and_walls.md) checks the outer boundary
separately.

In the groove we checked the entire box from 5.5 Å to the upper hull.
The table reports the widest passing strip among four candidate
widths. Every position in it can move straight up to the hull.
The exact maximum width remains unknown.

## What changes in Topography?

Both native groupings give the same wet regions and opening patches.
The original face query returns a `Channel` with two `Mouth` features
for the tube and a `Pocket` with one `Mouth` for the groove at each
tested radius. The local tests describe where a probe can escape.
They leave these assignments unchanged.

## Reproduce the figures

Save the {download}`notebook <inspect_passage.ipynb>` with the four
archives and run it in that directory with Python and Matplotlib.

| Case | Profiles |
| --- | --- |
| Tube | {download}`1.2 Å <passage_straight_tube_narrow_dense_12_v1.json.gz>` · {download}`1.4 Å <passage_straight_tube_narrow_dense_14_v1.json.gz>` |
| Groove | {download}`1.4 Å <passage_surface_groove_14_v1.json.gz>` · {download}`2.2 Å <passage_surface_groove_22_v1.json.gz>` |

The archives use the coordinates and radii of the public query.
The tube reader assigns argon a radius one binary64 step larger
than the original validator input. The bent path passes with both
models. The [opening survey](opening_shape.md) supplies the free
volume bounds used to calculate the excluded volume.

```{toctree}
:hidden:

passage_protocol
inspect_passage
```

# Stability of local shape across radii and sections

The [local shape study](local_shape_and_closure.md) found
groove-like and cleft-like portions of a single stepped cut.
This follow-up checks whether changing the probe or the
section moves those findings along their supporting geometry.

## Compare the same support across settings

Use the seven planar controls. In the radius series, set the
section 0.7 Å inside the mouth and test probe radii of 1.3, 1.4
and 1.5 Å. In the section series, fix the probe radius at 1.4 Å
and sample planes 0.7, 1.4 and 2.8 Å inside the mouth. Keep the
maximum measurement span at 1.4 Å throughout. This keeps the
size of the measurement intervals independent of the tested
probe radius.

The course candidates come from the strict DFND capture and
the free power-cell edges of each section. The straight
construction centerline and bent construction legs enter
only when comparing results. For each admitted shape, project
its support onto these references using a fixed 1.4 Å planar
distance tolerance, bounding the covered intervals. Weight
the resulting fractions by each leg's physical length.

For one shape, the **common footprint** is the reference
interval guaranteed to be covered in every tested setting,
after removing locations that might also be attributed to
the other shape in any of those settings. The **observed
envelope** covers all locations that might be assigned that
shape in at least one setting. These fractions describe the
reference route within the chosen tolerance. They quantify
spatial agreement across the sampled settings.

## Separate a change in location from a change in shape

| Control and admitted shape | Common footprint across radii | Common footprint across sections |
| --- | ---: | ---: |
| Wide cut, groove candidate | 82.58% | 82.58% |
| Narrow cut, cleft candidate | 100% | 100% |
| Stepped floor, groove candidate | 47.45% | 0% |
| Stepped floor, cleft candidate | 45.50% | 45.50% |
| Shallow bent cut, groove candidate | 72.10% | 10.66% |
| Deep bent cut, cleft candidate | 97.95% | 97.95% |

The compact and transitional cuts remain unresolved at all
settings and supply no admitted footprint.

The stepped floor keeps both interpretations at all five
settings. In the fixed-depth radius comparison, its groove-like
run has a common footprint covering 47.45% of the reference and
its cleft-like run covers 45.50%. With independent courses on
the three section depths, the cleft-like common footprint
stays at 45.50% and the groove-like common footprint becomes
empty. On the shallow side the selected course moves from about
0.7 to 2.8 Å from the reference line. The resulting location
change matters even though every section still admits a
groove-like run.

## Verify the voids at the smaller radius

At 1.3 Å the two bent cuts develop interstitial voids in the
underlying 3.75 Å lattice. For each reported void, certify a
free center in its own lattice cell and a closed shell from
the hull of that cell's retained corners. Through the tested
radius, the expanded balls cover every facet triangle of
the certified cells. Those triangles have only cube edges
and face diagonals, so their greatest circumradius is
the lattice spacing times $\sqrt{2/3}$. The cell center is
farther from any lattice site than the expanded radius.

This construction also certifies some cells missing one
corner. The three neighboring corners replace it with a
covered equilateral triangle. Match the centers to the
strict DFND components individually. This keeps the
interstitial findings separate from the one open depression
whose shape is being compared.

| Bent cut | Certified voids at 1.3 Å | Complete cubes | Clipped cubes |
| --- | ---: | ---: | ---: |
| Shallow | 411 | 396 | 15 |
| Deep | 255 | 240 | 15 |

## Check a transferred support

An independently selected deep route can move sideways even
when the shallow course could have continued into the deeper
section. To test this, translate the near-mouth route from
0.7 to 2.8 Å depth at the fixed 1.4 Å probe. Each edge sweeps
a rectangle. Check its hull containment and minimum exact
squared-distance margin against every expanded atom. A full
trace also needs to stay in the same public `Pocket` when
queried at the target depth. A partial transfer retains only
the edges whose whole rectangles are clear.

The stepped floor and both bent cuts pass the entire sweep.
The smallest squared-distance margins are 1.6341 Å² for the
stepped floor and 3.7941 Å² for each bent cut. The three
transferred paths remain in the original public pocket.
Thus a laterally displaced route chosen in the deeper
section can coexist with a geometrically valid continuation
of the earlier route. Keeping the certified continuation
would preserve a common support for comparing the shape.

For this family of controls, a shape record should retain the
source support, the measured radius and depth, and the observed
and common footprints for the requested comparisons. A future
whole-feature summary needs an explicit way to represent mixed
shapes and stretches without a stable assignment.

## Reproduce the study

```bash
python -m devtools.benchlab.wet_shape_stability /tmp/shape_stability_v1.json.gz
python -m devtools.benchlab.wet_shape_stability /tmp/shape_section_transfer_v1.json.gz --transfer --case stepped_floor --case shallow --case deep
```

The study uses SciPy/Qhull and the strict Python backend with
one worker. The {download}`stability receipt <shape_stability_v1.json.gz>`
includes the result keys, shape runs and projected footprints.
The {download}`section transfer receipt <shape_section_transfer_v1.json.gz>`
records the checked rectangles and public route evidence.

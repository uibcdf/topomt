# Does the recess end the trench or lie beside it?

**Reservation on 28 December 2026 under [#179](https://git.uibcdf.org/MolI/topomt/issues/179).**
These four constructions precede the first DFND observations.
They test [competing roles](wet_morphology_hierarchy.md#how-to-test-dominance)
in delivery 2. The [passage experiment](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/pass_restrictions.md)
shows why each proposed interior needs a separate test of escape.
Here we can close a neck by changing the probe alone.

## Construction

Take a simple cubic lattice of pitch $h=0.25$ nm. Coordinates in
the table are multiples of $h$. Each surviving site has radius
$h/2$. Choose every integer coordinate in the specified box including
its endpoints, with the top at $z=0$. Remove the common trench
$[-3,3]\times[-1,1]\times[-1,0]$ and the entries in the table.
Retain the eight corner sites. Assign atom indices in increasing
lexicographic order of the retained triples within each model.

| Model | Full box in x, y, z | Neck site removed | Recess removed in x, y, z | Retained sites |
| --- | --- | --- | --- | ---: |
| Terminal | −4…7, −2…2, −3…0 | (4, 0, −1) | 5…6, −1…1, −2…−1 | 185 |
| Lateral | −4…4, −2…5, −3…0 | (0, 2, −1) | −1…1, 3…4, −2…−1 | 233 |
| Larger terminal | −4…8, −2…2, −4…0 | (4, 0, −1) | 5…7, −1…1, −3…−1 | 255 |
| Paired | −7…7, −2…2, −3…0 | Terminal and its reflection in x = 0 | Terminal and its reflection in x = 0 | 232 |

The first two use congruent missing blocks and the same exposed
trench. Their outer boxes differ. Verify actual free volumes, contact
supports and the opening on the original hull of each model before
attributing a difference to orientation. The third changes the size
of the interior at the terminal neck. The fourth has exact reflection
symmetry. Compare physical supports under reflection without assuming
any symmetry of the particular Delaunay tetrahedra or their IDs.

## Predictions fixed before observing the detector

* Probe radii are $3h/8$, $7h/16$, $h/2$ and $17h/32$.
  A retained site's expanded ball covers its whole nearest lattice
  cube even at the smallest radius since $7/8>\sqrt{3}/2$.
  Thus only the top of the trench can have exterior access.
* At the first two radii a center can pass through the vacant neck.
  Start on the exposed course at $(0,0,-1/2)$, descend to
  $(0,0,-1)$ and follow the missing row along the signed neck axis.
  Finish at the recess center by descending at axial coordinate
  $11/2$ for the terminal block, $7/2$ for the lateral block or
  $6$ for the larger terminal block. Check each complete segment
  against every site. The paired block also has the reflected route.
* The central neck plane has one vacancy surrounded by a complete
  lattice. In its central tile, a cardinal neighbor is at most one
  pitch away, with equality only at the vacant center. All other
  tiles are covered. At $h/2$ exact contact excludes the last center
  on the section. The entire plane remains blocked for the largest
  probe. Each block center still fits at both radii. Verify the finite
  region inventory, the source of each survivor and the original
  opening independently. Keep unanticipated regions in the report.
* Keep the course from $(-2,0,-1/2)$ to $(2,0,-1/2)$ and the
  vertical exits at both ends and the middle fixed. These paths
  should stay open for all four probes. In the lateral case the
  projected neck joins between the two end stations. In the
  terminal case it continues past one end. The central course
  alone therefore cannot identify the role of the recess.

## Acceptance and limits

Begin with the terminal model and its independent geometry. Freeze
the input and certificates before the native replay. At the open
radii test the plane through the neck and parallel planes a quarter
pitch on either side. Select their connected free patches through
the missing row. Check which positions, original exits, volumes and
lining supports change across these alternatives. Treat any surviving
bypass as evidence against a necessary entrance. At closure query
the entire plane independently before interpreting an unavailable
station. An occluded point alone cannot establish a blocked plane.

At each stage compare strict Python and Rust on the same SciPy/Qhull
mesh with shared faces, positive-area dry adjacency, one worker and
zero size filter. Check the wet and dry graphs and the public parent,
opening, probe profiles and competing extents. Prove membership on
each capture before comparing across radii. A symmetric pair must
retain both alternatives. Record unresolved shape, extent or
dominance even if the access tests succeed.

A terminal attachment may be a covered continuation of a groove.
Neither its orientation nor its size alone identifies a principal
pocket. Require separate evidence for a continuous exposed course,
a localized entrance and an interior for which that entrance
controls escape. Compare the four models before considering any
classification rule. These are development controls. Keep independent
cases for the subsequent classification review.

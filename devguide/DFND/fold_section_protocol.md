# A local section through each verified fold

Use the [two original folds](../../docs/content/benchlab/synthetic/edge_cavity/folded_frames.md)
at 1.1 Å under [#178](https://git.uibcdf.org/MolI/topomt/issues/178).
Freeze the source edges, the two patch IDs per edge, their previously
checked midpoint and the chord joining the two supporting planes. Use the
same edges as controls at 1.4 Å and retain any ambiguity.

1. Intersect the edge with the complement of all expanded balls. Enclose
   the width of the connected free interval containing the witness.
   A zero-length contact cannot establish a width.
2. Pick an inward direction by projecting the displacement toward the
   mean of the hull vertices perpendicular to the edge. This choice is
   independent of plane ordering. Check strict entry into the hull.
3. Bound the first wall over the middle half of the guaranteed interval,
   with exact projections and outward-rounded distances. Start at half
   of the lower depth bound, rounding the step down. Try up to eight
   successive halvings if the swept surfaces fail. Record the actual inset.
4. Require clearance and containment for the full translated strip, the
   original cross-plane chord as it translates, and the two links from
   its endpoints to the witness throughout that translation. At the
   retained inset measure the two wall distances parallel to the edge.
   If either side lacks a certified wall, leave the width unresolved.
5. Keep mouth identity, boundary width, inward depth and interior width
   distinct. An admissible local inset gives no global axis or family
   assignment. A failed transfer leaves other correspondences open.

## Observations on 31 December

The [two sections](../../docs/content/benchlab/synthetic/edge_cavity/folded_frames.md#how-far-does-the-fold-continue-inside)
pass at the first inset. The retained path uses the public clearance
reader on the reconstituted pocket. Compare the limiting atoms with
the public contact report. The [replay](../../devtools/benchlab/fold_sections.py)
independently checks closest points on segments to either end of each
wall distance enclosure. Only a single surviving site justifies a unique
limiting atom. Keep multiple candidates on ties or insufficient precision.
The [test](../../devtools/tests/test_fold_sections.py) covers a tie, a
free hull exit, a blocked start, two independently cleared transitions
and the difference between support atoms and physical wall atoms.

## Continuous transverse widths

The [continuation](../../devtools/benchlab/fold_course.py) uses the
same starting point and direction on each fold. In each of eight
consecutive quarters of the previous inset, bound the first wall
distance from **every** origin on the interval in both edge directions.
An uncovered direction or a possible blocked origin ends the series.

Project every site onto the rectangle swept up to the outward upper
distance bound. Clamping each orthogonal coordinate gives the exact
minimum distance. Reject a site only when its expanded sphere misses
this rectangle. Require a single remaining site per side before
claiming a trend. As the origin advances, the site's coordinate along
the transverse ray stays constant. When its longitudinal projection
is at or beyond the far end, its perpendicular distance to the ray
decreases strictly. The first transverse distance then decreases too.
Reverse the argument for a projection behind the start. Keep an
interior turn, opposing trends or alternative sites undetermined.

The [two series](../../docs/content/benchlab/synthetic/edge_cavity/folded_frames.md#do-the-walls-keep-closing-in)
reach the prescribed limit on all 16 intervals. The original public
crossings bind both paths to one mouth. Widths decrease strictly with
the same limiting pair on each path through twice the tested inset.
The continuation is a local geometric result. It leaves the full
longitudinal course, competing origins and a whole-feature extent open.

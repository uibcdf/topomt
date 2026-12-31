# Local frames on an oblique or folded mouth

The [corner cavity](index.md) carries the same physical mouth on one
oblique face at 1.4 Å and across three faces at 1.1 Å. A local frame
lets us measure the shape of each open patch and follow a path
across the changes of plane.

## A metric on each supporting plane

Match the strict boundary patches to their exact hull planes. Choose
one carrier edge as a tangent and form a perpendicular tangent from
the plane normal. Use the two unnormalized basis vectors and keep
their squared lengths as the diagonal metric of the chart. The
coordinates and the inverse map are rational. Round trips and
pairwise distances on the opening witnesses and carrier vertices
agree exactly with their Cartesian values. Subdividing a plane into
several triangular carriers preserves the metric.

Compute the available area on each patch from the probe-expanded
atom balls. The tangent basis provides coordinates for measurements.
A preferred axis of a cavity would need evidence from the shape of
its accessible space.

| Probe | Supporting planes | Free areas on the planes (Å²) | Public mouth count |
| ---: | ---: | ---: | ---: |
| 1.4 Å | 1 | 7.727919 | 1 |
| 1.1 Å | 3 | 12.193559, 0.003763, 0.002158 | 1 |

The two smaller supports together account for about **0.049%** of
the opening area at 1.1 Å. Their small area and their membership in
the same mouth are separate measurements.

## Certify the passages across folds

Intersect the expanded spheres with a candidate shared hull edge.
Subtract the blocked parameter intervals and keep a strictly clear
subsegment of every resolved free interval. Use its midpoint to
identify both incident patches in the strict result. A free point
with positive clearance has a neighborhood on each plane. We
certify this by constructing a triangle on each side whose vertices
lie within a common ball of known clearance. The convex triangle
then lies entirely in free space on its carrier.

| Shared edge (source atom IDs) | Certified free length, at least (Å) | Certified free area on each side, at least (Å²) |
| --- | ---: | ---: |
| 143–207 | 0.02105 | 0.0001106, 0.0000339 |
| 199–207 | 0.01631 | 0.0000665, 0.0000464 |

The table gives conservative lower bounds for these witnesses.
Larger free subsegments and areas can exist. A shared edge in the
mesh alone supplies neither positive clearance nor a transition.

At each fold the chord joining the two certified face points
passes through the hull interior. Every point of each chord is
clear against the atom balls. The public route query checks both
chords and assigns both endpoints to the original `Mouth`.

A second path follows the boundary. It connects the free
witnesses of the two smaller planes by crossing both folds and
the larger patch between them. All its straight segments clear
the expanded atom balls and lie on the three planes. Its length
is about **4.360 Å**. The public route query also assigns both
endpoints of this path to the original mouth. This is one
certified path through the fold. Inferring a longitudinal axis
would require separate evidence from the shape of the cavity.

The [transfer study](../wet_morphology_controls/folded_and_covered_transfer.md)
checks how much of this course can follow the same support at larger
insets and measures where the fold chords first encounter atoms.

## How far does the fold continue inside?

The two short segments in the first table prove that crossing is
possible. How much of each edge is actually free? And which atoms
limit the width just inside the pocket?

Start from the same crossing point on each edge. Subtract the intervals
blocked by **all 208 expanded spheres** and retain the free interval
containing that point. The first column of widths below measures this
entire interval. The second measures a parallel section inside the hull.

| Edge | Free width on the edge (Å) | Inward step (Å) | Interior width (Å) | Limiting atoms |
| --- | ---: | ---: | ---: | --- |
| 143–207 | 0.12117 | 0.02481 | 0.09134 | 142 and 175 |
| 199–207 | 0.09479 | 0.01604 | 0.07215 | 198 and 203 |

The widths describe the space available to the **center** of a 1.1 Å
probe. Its radius is already included in each expanded sphere. At
1.4 Å the original two edges are fully covered. The main face still
provides an opening.

To define inward motion at the crease, take the vector from the crossing
point toward the mean of the hull vertices. Remove the component parallel
to the edge. For every starting point in the middle half of the clear
interval, bound the distance to the first expanded atom along this
direction. The resulting depth ranges, rounded outward, are
**0.04962–0.15731 Å** and **0.03207–0.09955 Å**. These are local distances
to a wall. The floor of the pocket may be much farther away in a different
direction.

Move inward by half the guaranteed depth. Check the entire surface swept
by the middle band, the original crossing chord and its connections to
the crossing point. The public route query assigns both ends of each
interior detour to the original mouth. At the new position, follow the
edge direction both ways to a wall. Each of the four first contacts
has a unique limiting atom. All four are wall atoms in `POC-1`.

The parent pocket illustrates why the distinction matters. Its
tetrahedra use 10 source atoms. Its physical wall contains 12 atoms,
all contactable here. Atoms 136, 166 and 167 contribute to the wall
from outside the tetrahedral support. Atom 206 belongs to the support
and contributes no wall. Selecting the lining by tetrahedron vertices
alone would miss three atoms and add one.

These sections establish continuity over a short distance. The earlier
transfer toward the hull centroid used a different direction and a
larger displacement. Neither measurement selects a longitudinal axis
or a separate topographic feature.

The {download}`section measurements <fold_sections_v1.json>` contain
the rational bounds, the two paths and all three atom lists.

## Do the walls keep closing in?

Continue along each inward direction to twice the inset. Divide
the interval into eight equal parts. For every position in each
part, bound how far the center can move in either direction parallel
to the crease. Each side keeps a single limiting atom throughout.
The distance to each wall decreases strictly over the whole interval.

| Crease atoms | Limiting atoms | Width at the crease (Å) | At the inset (Å) | At twice the inset (Å) |
| --- | --- | ---: | ---: | ---: |
| 143, 207 | 142, 175 | 0.121175 | 0.091340 | 0.062289 |
| 199, 207 | 198, 203 | 0.094787 | 0.072148 | 0.049882 |

The {download}`interval checks <fold_course_v1.json>` cover the two
short paths. They leave room for competing courses farther inside.
The [funnel](../surface_funnel/index.md) illustrates why a few
decreasing widths would give weaker evidence.

## Replay

The {download}`frozen results <folded_mouth_frames_v1.json.gz>`
record the planes, rational bases, free area bounds, edge
witnesses, face triangles and public route checks. The profiles
reuse the independently checked hull and atom model. The replay
uses SciPy/Qhull and the strict Python backend with one worker.

```bash
python -m devtools.benchlab.folded_mouth_frames /tmp/folded_mouth_frames_v1.json.gz
python -m devtools.benchlab.fold_sections
python -m devtools.benchlab.fold_course
```

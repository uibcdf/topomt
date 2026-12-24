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

## Replay

The {download}`frozen results <folded_mouth_frames_v1.json.gz>`
record the planes, rational bases, free area bounds, edge
witnesses, face triangles and public route checks. The profiles
reuse the independently checked hull and atom model. The replay
uses SciPy/Qhull and the strict Python backend with one worker.

```bash
python -m devtools.benchlab.folded_mouth_frames /tmp/folded_mouth_frames_v1.json.gz
```

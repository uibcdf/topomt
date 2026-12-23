# Local shape and closure on a common support

The [automatic support study](local_support_selection.md) found
that the narrow and transitional cuts have the same extent of
facing walls at a reach of four probe radii. Here, measure depth
and width along the same inferred courses. A separate geometry
tests whether a volume in one part of a feature can remain
enclosed throughout a radius interval while another part stays
open.

## Measure depth and width throughout a course span

Use the saved near-mouth courses from the strict 1.4 Å captures.
Split each course edge into pieces no longer than a probe radius.
Project each piece to the hull carrier and bound the first wall
hit along its inward normal. At each possible depth, measure
the width from the two first wall hits in the direction
perpendicular to the course, at half the local depth.

Every atomic sphere supplies a bound on how soon it can block
a ray and, when possible, how soon it blocks every ray from the
span. For width, the ray origins sweep a rectangle covering
the complete half-depth interval. Exact nearest and farthest
distances to these origin sets give the wall-distance bounds.
The calculation checks the hull and strict clearance of all
origins, retaining an unresolved span when a common first-hit
bound is missing.

| Control | Local interpretation | Length of each admitted run |
| --- | --- | ---: |
| Wide cut | Groove candidate | 27.59 Å |
| Narrow cut | Cleft candidate | 25.00 Å |
| Compact well | Unresolved | — |
| Stepped floor | Groove and cleft candidates in the same `Pocket` | 14.42 and 11.80 Å |
| Transitional cut | Unresolved | — |
| Shallow bent cut | Groove candidate | 26.41 Å |
| Deep bent cut | Cleft candidate | 44.26 Å |

A candidate needs separated depth and width bounds over the
span and a contiguous run longer than its maximum width bound.
The comparison admits a groove candidate when the depth bound
lies below the width and a cleft candidate when it lies above.
The transitional cut has small stretches on both sides of
equality, with neither forming an admitted run. At the center
of the narrow control, the across-course width is 6.65 Å and
the along-course distance between terminal walls is 31.65 Å.
Both directions meet walls. The direction of the measured
width matters. Some end spans of the wide cut also give local
cleft-like ratios, and their run is too short to admit that
interpretation under the trial.

The labels describe the admitted runs under this measurement
convention. The strict catalogue records the open parent and
its mouth. This test supports retaining a local shape profile
with unresolved intervals and reviewing any whole-feature
summary separately.

## Close one lobe while another stays open

The system contains 171 atoms on a 2.5 Å lattice. Two shafts
reach the hull and a buried passage connects them. Four larger
atoms surround the left shaft at the hull. Another ring of
larger atoms lies in the middle of the passage. The right shaft
keeps its original atomic radii.

With a probe radius of 0.9375 Å, exact all-atom distance tests
show straight routes from both anchors to their own openings
and a clear path between them. At 1.09375 Å, cover all six
boundary planes of the left half-box, including the middle
separator, with expanded balls. Each covered quadrant is
certified by convexity using its vertices. Near a missing
lattice site, two triangles within the quadrant are each
covered by one of its expanded neighbors.

At 1.2109375 Å, a fixed box in the left lobe is strictly free
and the straight route from the right anchor to the exterior
is still free. Nesting proves both statements throughout the
interval from closure, including a **fixed enclosed volume
of 0.03052 Å³** in the left lobe. This is a lower bound on
persistent volume. The hull of the full system remains open
through the right shaft.

| Radius (Å) | Left anchor | Right anchor |
| ---: | --- | --- |
| 0.9375 | Open in `CHA-1` | Open in the same `CHA-1` |
| 1.09375 | Enclosed in `VOI-1` | Open in `POC-1` |
| 1.15234 | Enclosed in `VOI-1` | Open in `POC-1` |
| 1.21094 | Enclosed in `VOI-1` | Open in `POC-1` |

The public access samples identify the anchor's component and
openings within each captured result. The exact construction
provides the continuous interval between the sampled radii.
This case supplies a local trapping control with an exterior
route still available in a different part of the original
feature.

## Reproduce the study

```bash
python -m devtools.benchlab.local_wet_shape /tmp/local_shape_v1.json.gz
python -m devtools.benchlab.local_wet_closure /tmp/local_closure_v1.json.gz
```

The {download}`local shape receipt <local_shape_v1.json.gz>`
keeps the captured result IDs, exact depth and width intervals,
and admitted runs. The
{download}`local closure receipt <local_closure_v1.json.gz>`
records the covered planes, enclosure box, right exit and public
anchor samples. The DFND capture uses SciPy/Qhull and the strict
Python backend with one worker.

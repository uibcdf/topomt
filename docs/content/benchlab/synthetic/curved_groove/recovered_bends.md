# Which inferred paths preserve the bend?

A route can be free from end to end and still cut across a turn.
The [partial-roof study](../partly_covered_groove/interior_course.md)
recovered a hidden straight stretch from inside the DFN. Here we
try the same selection on the shallow and deep versions of the bent
depression. Their shared upper opening admits a separate route
inferred from the aperture.

## Compare continuous coverage

Use the three construction legs only to score the routes. Project
each checked route onto the horizontal plane. For each leg, measure
the fraction of its length within one and within two probe radii
of the projected segments. These are geometric comparisons of
footprints. A projected overlap does not certify coverage through
the depth of the cavity.

The calculation splits where the closest point switches between
an end and the interior of a candidate segment. On each piece the
squared distance is a quadratic. Solve its inequality with
outward and inward square-root bounds, and union the intervals
before summing lengths. This covers the entire leg between
stations and retains gaps even when endpoints agree.

Compare the original visibility-graph trace with the result of
taking the longest checked shortcuts. Try a second simplification
that keeps every replaced trace vertex within half a probe radius
of the proposed chord. Distance to a chord is convex, so the bound
also applies between those vertices in three dimensions. Each
retained edge must clear all the atoms. The half-radius bound
is a trial displacement scale.

## Results

Each triple gives the percentage of each successive construction
leg within **one probe radius** of the projected route, rounded to
one decimal place. The archive also includes the two-radius scale.

| Model | Probe | From the aperture | Interior witness trace | Longest checked shortcuts | Displacement-limited shortcuts |
| --- | ---: | ---: | ---: | ---: | ---: |
| Shallow | 1.4 Å | 97.4 / 97.4 / 100 | 0.9 / 2.8 / 0 | 36.5 / 0 / 51.0 | 5.8 / 5.8 / 0 |
| Shallow | 1.6 Å | 100 / 100 / 100 | 14.2 / 37.4 / 0 | 45.4 / 28.1 / 29.9 | 14.2 / 37.4 / 0 |
| Deep | 1.4 Å | 97.4 / 97.4 / 100 | Unresolved | Unresolved | Unresolved |
| Deep | 1.6 Å | 100 / 100 / 100 | 98.5 / 99.1 / 100 | 43.2 / 24.8 / 100 | 98.5 / 99.0 / 99.9 |

The direct chord between the ends of each measured route is
blocked. The three interior paths that the trial accepts still
turn. The public route check confirms their checked escape to the
original opening. The aperture path covers all three legs at the
two-radius scale for both models at both probes.

At 1.6 Å in the deep cut, the raw trace covers most of the known
course. Taking the longest free chords cuts across the turn.
Limiting displacement reduces 15 vertices to nine and retains
almost all of the raw footprint. In the shallow cuts the original
trace already follows a different course. The displacement limit
keeps its geometry and has limited effect on agreement with the
construction. These are physically admissible routes with
different value as summaries of the shape.

At 1.4 Å in the deep cut, the largest connected projected span in
the auxiliary graph is 92.0% at both three and four probe radii of
edge reach. It falls short of the existing 95% sample-span
criterion. The strict DFN and its registered `Pocket` and `Mouth`
remain supported by the frozen controls.

The [deep route follow-up](../wet_morphology_controls/index.md)
recovers the bend at 1.4 Å on a shallow section and certifies the
whole ribbon swept by translating that route to the deep interior.

## One oblique mouth and one mouth across a corner

The [corner cavity](../edge_cavity/index.md) gives a separate
check of the domain of the observer. The physical opening uses
three hull planes at 1.1 Å and one oblique plane at 1.4 Å. The
strict result at each cut has one `Pocket` and one `Mouth`.
The course observer returns an unsupported opening plane at
both cuts because its reference construction requires a single
rectangular Cartesian face.

A visible aperture supplies a course on the matched bends,
while the interior proposal covers a hidden stretch in the
partial-roof control. Geometry checks qualify individual
paths. Assigning a representative course in a cavity with
an oblique or folded opening still requires a separate geometric
construction and controls.

The [corner follow-up](../edge_cavity/folded_frames.md) now constructs
exact local frames on the oblique supports and checks the two
physical transitions. Its measurements describe the aperture
and the paths across it.

## Add interior sections in the shallow cut

Translate the original mouth plane inward by one half to two
and a half probe radii, in steps of half a radius. Reconstruct the
planar free space from the expanded atom balls on each section.
Find a route on its free power-cell edges and check reassembled
segments against all atoms and the original public pocket. The
construction legs enter only when scoring the projection.

Each triple is the percentage of the three construction legs
within one probe radius of the projected interior route.

| Depth in probe radii | Probe 1.4 Å | Probe 1.6 Å |
| ---: | ---: | ---: |
| 0.5 | 97.4 / 97.4 / 100 | 100 / 100 / 100 |
| 1.0 | 83.3 / 78.1 / 100 | 83.3 / 75.0 / 100 |
| 1.5 | 15.6 / 40.6 / 23.4 | 15.4 / 39.2 / 23.2 |
| 2.0 | 9.4 / 15.7 / 14.1 | 8.3 / 10.5 / 12.5 |
| 2.5 | 3.2 / 29.1 / 4.7 | 1.2 / 74.8 / 1.8 |

The near-mouth section recovers the bend in both cuts. Every
deeper section also admits a checked interior route, with strong
variation in projected coverage. Preserve the chosen height with
each course. This scan measures one shallow, exposed depression
with a single Cartesian mouth plane. A path here gives evidence
about the selected slice and its parent feature.

## Replay

The {download}`versioned observations <bent_course_recovery_v1.json.gz>`
include rational coverage bounds, the accepted paths and the
unresolved graph diagnostics. The tests use SciPy/Qhull and the
strict Python backend with one worker.

```bash
python -m devtools.benchlab.bent_course_recovery /tmp/bent_course_recovery_v1.json.gz
```

The {download}`section observations <shallow_section_routes_v1.json.gz>`
retain the exact paths and coverage at one and two probe radii.

```bash
python -m devtools.benchlab.shallow_section_routes /tmp/shallow_section_routes_v1.json.gz
```

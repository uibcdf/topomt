# Follow the same course across a fold or beneath a roof

The [planar stability study](shape_stability.md) transferred the
same course between sections in three exposed depressions.
The two controls here ask how much of the original course
can survive that comparison when a mouth folds or a roof
limits its interior passage.

## Certify the full sweep

Track each edge of the original course and its corresponding
edge at the new position. Each pair of edges is parallel and
has the same orientation. A translation or a positive
homothety makes it sweep a quadrilateral, which we split into
two triangles. Hull convexity proves containment from the
vertices. An exact point-to-triangle distance test checks the
entire surface against each probe-expanded atom. An axis-aligned
box supplies a cheaper lower bound for distant atoms.

If an entire sweep fails, subdivide its source edge into
intervals. A clear interval has positive clearance everywhere
on its sweep. A destination interval wholly inside one expanded
atom is blocked. Intervals whose whole sweep cannot be proved
with the subdivision budget retain unresolved coverage.
Report both the sum and the longest continuous run using
length along the original source course. The longest run at
each retained target is checked by the public route query.

## Push the corner course inward

Use the [exact corner charts](../edge_cavity/folded_frames.md)
at 1.1 and 1.4 Å. Move each point toward the centroid of the
atomic-center hull by the same fraction of its displacement.
This gives a unique correspondence on shared edges. Check both
fold chords separately at 1.1 Å. Record signed inset depths in
the original carrier's normal direction. For each clear span,
attempt the first-wall depth and two-sided width bounds in
that carrier's frame. Missing bounds and separate carrier
directions stay visible in the record.

| Inward transfer | Folded mouth, retained course (Å) | Original fold chords certified | Oblique mouth, retained course (Å) |
| --- | ---: | ---: | ---: |
| Original near-surface inset | 4.360 of 4.360 | 2 | 2.878 of 2.878 |
| One part in 128 toward the centroid | 4.223 | 0 | 2.608 |
| One part in 64 | 3.405 | 0 | 2.518 |
| One part in 32 | 2.860 | 0 | 2.069 |
| One part in 8 | 0 | 0 | 0 |

At one part in 32 the main carrier's inset is about 0.312 Å.
Its longest retained route lies inside the original `Pocket`.
Both short fold chords already encounter expanded atoms at
one part in 128. The geometric conclusion concerns the chosen
correspondence from the original fold transition. An alternative
route in the interior would require its own certificate. Across
the retained corner spans, the transverse rays fail to establish
a complete two-wall width in these charts, so this experiment
leaves their local shape unresolved.

The single oblique plane also allows a pure normal translation
at the same perpendicular depth. At 0.312 Å the normal translation
retains 1.979 Å of the original course, compared with 2.069 Å for
the centroid-directed transfer. Both retain the full near-surface
course and have no certified span at the deepest tested section.

## Compare the same interior station with and without the roof

Use the saved [interior witness courses](../partly_covered_groove/interior_course.md)
at both probe radii, sampling vertical translations in both
directions. The station closest to the independent reference
point near $x=-8$ Å supplies a local test under the roof.
Check the corresponding vertical transfer and the route from
the moved station back through the original detour to the
same `Mouth`. Then test that exact position and transverse
direction with the roof atoms removed. This keeps the
shape measurement at the same physical location.

Record the distance downward to the floor, the first event
upward, and the local transverse width. A free upward ray
reaching the hull and a ray hitting the roof are different
access observations. The floor distance and width describe
the measured section of the center space. These measurements
use the same `Pocket` query and a known original mouth
within each model and radius.

| Probe | Largest checked symmetric shift retaining the 21.25 Å covered course | Station's checked exit |
| ---: | ---: | --- |
| 1.2 Å | ±0.300 Å | Original detour to the mouth |
| 1.4 Å | ±0.04375 Å | Original detour to the mouth |

At 1.4 Å, moving the station up by 0.0875 Å is blocked in
the roofed model. The same transfer is clear in the open
control. Moving the station down by 0.0875 Å is blocked by
the floor in both models. At the smaller upward displacement
of 0.04375 Å the covered station still reaches the original
mouth via its detour and the distance to the first upper
wall is about 0.039 Å. Its local transverse width is 0.158 Å
with the roof and 0.555 Å in the open model at the exact
same position. A measurement closer to the roof can therefore
change both the available width and the escape route.

## Implications for the shape catalogue

Keep a local shape attached to the support on which its
dimensions and continuity were measured. Retain probe
radius and section geometry alongside the result. The
covered groove illustrates a local restriction on
movement with a certified path to the same exterior
mouth. The corner illustrates a valid route with
unresolved shape. These are useful states to expose when
reviewing a future shape record. Public catalogue
promotion is tracked under
[#178](https://git.uibcdf.org/MolI/topomt/issues/178).

## Replay

```bash
python -m devtools.benchlab.folded_course_transfer /tmp/folded_course_transfer_v1.json.gz
```

The {download}`frozen observations <folded_course_transfer_v1.json.gz>`
contain the source digests, recorded query and feature IDs,
certified coverage, local dimensions and checked detours.
The comparison uses SciPy/Qhull and the strict Python backend
with one worker.

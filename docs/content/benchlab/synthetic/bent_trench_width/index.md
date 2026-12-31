# One opening and two shapes around a bend

Can one connected feature contain a cleft and a groove with
the same floor depth? This control carves a right angle into a
cubic lattice. The walls stand 10 Å above the floor. The arms
have different widths and meet beneath one opening. The
553 atoms have radius 1.25 Å, and the probe also has radius 1.25 Å.

```{figure} course.png
:alt: Four top views of an L-shaped trench. The supplied route turns at right angles and the dashed chord crosses the solid. All three inferred measurements mark a cleft on the horizontal arm and a groove on the vertical arm. Grey route segments mark unresolved intervals.

Grey fill marks the space excluded to the probe center on a
section 0.625 Å below the top. The first panel shows the two
supplied reference strips and the blocked straight path. The
remaining panels measure the same inferred course with three
window sizes. Pink and green mark measured runs. Grey route
segments lack a resolved shape.
```

## Where can the probe move?

The two supplied stations lie on opposite sides of the bend.
Both have a vertical route to the top. Inside the trench the
probe can join them by turning at the elbow. The straight path
between the same stations overlaps the atoms in the inner wall.
The independent check tests every segment against all expanded
atomic spheres.

In the strict DFND capture both stations reach the same registered
`Pocket` and `Mouth`. The public route query returns `measured`
for the elbow and `blocked_route` for the straight path. Those
results reproduce after a local save and reload.

## What do the two arms look like?

On each supplied strip we bounded the depth to the floor and
the clear width at half that depth. The cubic floor gives the
same depth bounds in both arms. Nearest sites on the banks give
the independent width bounds below, rounded outward.

| Supplied strip | Length (Å) | Depth (Å) | Width (Å) | Local interpretation |
| --- | ---: | ---: | ---: | --- |
| Horizontal arm | 10.0 | 7.50–7.84 | 5.00–6.47 | Cleft-like |
| Vertical arm | 12.5 | 7.50–7.84 | 10.00–11.47 | Groove-like |

The inferred course uses the free section and its internal edges.
It receives neither the position of the bend nor the two reference
strips. We measure each short span using its own direction and then
using the direction over longer windows on the original route.
All four measurements recover the two shapes on their respective
arms. The runs and the supplied strips cover different lengths.

| Direction used | Cleft-like run (Å) | Groove-like run (Å) | Spans without a strict width-depth ordering |
| --- | ---: | ---: | ---: |
| Individual spans | 12.11 | 20.99 | 5 |
| 1 probe radius on each side | 13.82 | 20.90 | 4 |
| 2 probe radii on each side | 13.69 | 20.77 | 4 |
| 4 probe radii on each side | 13.54 | 20.47 | 4 |

Lengths for a window use the forward projection of each span.
Each longer window also identifies one short cleft-like span
that falls outside the supported runs. In the reader, all three
windows leave the same five spans unresolved across the bend
and the end of the wide arm. In the [straight-trench controls](../slotted_trench/index.md#measuring-across-a-longer-stretch-of-the-route),
the longest window also lost support on a deep slit at the
largest probe radius. Keep the scale and the measured portion
when reading the shape.

## Read the observations on their parent

The [BenchLab reader](../wet_morphology_controls/parent_shape_observations.md)
recovers both runs and the unresolved spans through the pocket's
captured spatial support. The two vertical routes end at its
original mouth. The measurements and their source atoms survive
reloading with pm as the length unit and renaming both display IDs.
The parent retains one opening and both local observations.
The [coverage follow-up](coverage.md) measures the room these
runs reach when projected across each arm.
The [inferred end cuts](../trench_and_recess/irregular_transfer.md#two-open-pieces-at-each-end-of-the-bend)
test whether either end becomes a separate mouthless piece.

## Reproduce the study

The Python replay uses the strict center-hull calculation with
SciPy/Qhull, shared faces, positive-area dry adjacency and one
worker. The independent reference covers the declared routes
and strips. The {download}`course receipt <course_v1.json.gz>`
includes their bounds, the native wet and dry signatures, and
the readback at every window.

```bash
python -m devtools.benchlab.bent_trench_width "$out/course_v1.json.gz"
python -m devtools.benchlab.plot_bent_trench_width "$out/course_v1.json.gz" "$out/course.png"
```

```{toctree}
:hidden:

coverage
```

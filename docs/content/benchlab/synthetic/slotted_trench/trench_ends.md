# Where does the shape stop at the ends of a trench?

The [first comparison](whole_shape_admission.md) put two planes at
the ends of the 8.75 Å course. At a probe radius of 0.9375 Å those
planes left about one fifth of the free-center volume outside the
measured strip. Here we follow the same trench toward both end walls
and compare what remains with a recess behind a neck.
The [inferred-cut follow-up](trench_end_inference.md) uses the same
fixtures without supplying the cut positions.

## A longer strip and two terminal bands

The end spheres cannot affect the course until it lies one expanded
sphere radius from their centers. This lets us extend the strip to
10.625 Å and retain the same independent depth and half-depth width
bounds. The extended slab gives an upper bound on how much volume
the course can describe. The two adjacent bands have some direct
access to the roof. The two outermost bands require a detour.

| Trench | Shape on the extended course | Share of free-center volume in the extended slab | Each band with roof access (Å³) | Each outermost band (Å³) |
| --- | --- | ---: | ---: | ---: |
| Shallow | Groove candidate | 95.93% | 3.866 | 0.187 |
| Deep | Cleft candidate | 95.72% | 14.268 | 0.747 |
| Equal depth and width at the midpoint | Unresolved | 95.44% | 8.278 | 0.637 |

The public partition recovers the same opening in the middle and
both bands next to it. The farther cuts at $|x|=5.78125$ Å delimit
the two bands with no original opening on their side. The independent
point and segment checks find a way out from each outer band through
the adjacent band. `Topography` identifies the original `Pocket` and
`Mouth` from points along both paths after save and reload. The pieces
in the arrangement describe spatial support at the selected planes.

## Closure can coincide with loss of fit

For these two outer bands the end wall is a complete rectangular
array of atoms. At any point beyond a cut, its distance to the
nearest atom of that wall is bounded by the maximum distance on the
cut itself. We exhibit an interior point on each cut attaining that
bound even with all the other atoms present. Its exact distance is
the square root of the squared longitudinal offset plus the squares
of the two largest half gaps of the array. The approximate probe
radius at which this distance is exhausted is 1.215583 Å for the
shallow and deep models and 1.298360 Å for the equality model.
When the entire plane loses free area, no center can fit beyond it.

The [lateral and reflected paired recesses](../trench_and_recess/recess_lineage.md)
give a different outcome. Each neck has zero free patches at 1.25 Å
and its distal volume still contains 48.043 Å³ of free-center space.
The lateral cut preserves one interior. The reflected pair preserves
two separate interiors of equal volume and one mouth on the common
approach. A detour alone is insufficient to support a subpocket.
For the selected cuts, the radius at which access ends and the
survival of the same distal volume distinguish the cases.

The deep trench can still trap a larger probe elsewhere in the
component. The terminal result concerns the two selected distal
bands. The equality case also keeps its unresolved shape. Automatic
selection of a course and an extent requires a separate test before
registering a whole feature or a subordinate feature.

## Reproduce the comparison

The receipts retain the exact geometric witnesses, the public volumes
and opening incidence, and the wet and dry baseline keys. These runs
use strict Python DFND with SciPy/Qhull and one worker.

- {download}`Shallow trench <trench_ends_shallow_v1.json.gz>`
- {download}`Deep trench <trench_ends_deep_v1.json.gz>`
- {download}`Equal depth and width <trench_ends_boundary_v1.json.gz>`
- {download}`Lateral and paired controls <trench_ends_recesses_v1.json.gz>`

```bash
out=$(mktemp -d)
for case in shallow deep boundary recesses; do
    python -m devtools.benchlab.trench_ends "$case" "$out/$case.json.gz"
done
```

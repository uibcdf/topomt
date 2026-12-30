# Can the whole trench be called a groove or a cleft?

The [slotted-trench study](index.md) measures a straight central
course in three exposed depressions. Its shallow and deep strips
give different shape readings. Here we check how much of each
feature the strip can describe and whether any larger probe can
remain inside after losing every route out.

## The central strip leaves part of the depression unmeasured

At 0.9375 Å, place two transverse planes at the endpoints of the
certified length. Follow their intersections with the captured wet
feature and sum the volume between them. This entire slab is an
upper bound on the support of the measured course. Some free space
in the slab can still lack local shape evidence. Its two ends add
a further 21–22% of the parent volume outside the measurement.

| Trench | Local shape along the strip | Maximum share inside the slab | Interior clearance maxima |
| --- | --- | ---: | ---: |
| Shallow | Groove candidate | 78.50% | 0 |
| Deep | Cleft candidate | 78.50% | 12 |
| Equal depth and width at the center | Unresolved | 78.22% | 4 |

The equal-depth-and-width trench also shows why these observables
must stay separate. It can trap a probe even though its shape
intervals overlap. A central width and depth comparison leaves
the end regions unassigned in all three cases.
The [follow-up](trench_ends.md) extends the measured course and
examines the terminal space with two more pairs of planes.

## The deep trench can trap a larger probe

For uniform atomic radii, the independently verified cells of
nearest centers are the same at every probe size. An interior
maximum of clearance must lie at a vertex surrounded in three
dimensions by its nearest centers. At every free interior vertex
we checked this condition against all atomic centers. The shallow
trench has no such maximum above the minimum tested clearance.
Every larger probe that can still fit can therefore reach the
original hull somewhere.

The deep and equal-depth-and-width trenches have exact interior
maxima and each gives a concrete trapping control. At 3.90625 Å
all six original hull faces are blocked. An interior point remains
free in each geometry. At 0.9375 Å the same point could leave by
a verified vertical path. At the larger radius the public
probe-access profile locates it in a `Void`.

## Openings, recesses and source atoms

The covered slot has six openings at 1.25 Å on one hull face.
Its native `Channel` label describes the aperture count. The
apertures alone supply no channel axis. At 1.5625 Å all six
openings close and the descendant is a `Void`.

The [lateral and paired recesses](../trench_and_recess/recess_lineage.md)
provide the separate case of delimited interiors with one shared
exterior approach. The lateral control has one verified recess.
The reflected pair has two equivalent interiors and supplies no
unique principal pocket. The three open-trench captures also
preserve their source atom roles after saving and reloading. In the
shallow trench, 42 atoms support the wet mesh and 61 bound its wall.

## Reproduce the comparison

The receipts combine the original references with Python strict
DFND, SciPy/Qhull and one worker. They retain the public aperture
and atom identities and the exact maxima and slab bounds.

- {download}`Shallow trench <closeout_shallow_v1.json.gz>`
- {download}`Deep trench <closeout_deep_v1.json.gz>`
- {download}`Equal depth and width <closeout_boundary_v1.json.gz>`
- {download}`Slot with six openings <closeout_slot_v1.json.gz>`
- {download}`Closed slot <closeout_slot_closed_v1.json.gz>`
- {download}`Lateral and paired recess dispositions <closeout_recesses_v1.json.gz>`

```bash
out=$(mktemp -d)
for case in shallow deep boundary slot slot_closed recesses; do
    python -m devtools.benchlab.static_morphology_closeout "$case" "$out/$case.json.gz"
done
```

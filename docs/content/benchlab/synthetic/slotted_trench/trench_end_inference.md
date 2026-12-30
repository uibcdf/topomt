# Can the analysis recover the ends and the recesses on its own?

The [supplied-cut study](trench_ends.md) established two ways a
terminal space can lose access to the mouth. The center can become
excluded throughout that space, or an interior can remain habitable
after its neck closes. Here the analysis receives the atomic spheres
and DFND captures. The original stations, cuts and volumes are held
back for comparison.

## Find where the exposed strip ends

The single mouth identifies a rectangular hull face. Its longer
tangent supplies a candidate course for these straight trenches.
The complete floor and banks bound depth and width along its centre.
The end grids separately bound where the mouth stops and where the
probe can still fit below that last opening. A plane inferred between
those bounds leaves a small piece beyond the projected mouth. A
probe center there can move inward and then out through the original
mouth. When the whole inferred plane loses free area, every center
position beyond it is also lost for these regular end walls.

| Trench | Candidate course shape | Distance of each cut from the centre (Å) | Free volume beyond each cut at 0.9375 Å (Å³) | Probe radius at loss of distal fit (Å) |
| --- | --- | ---: | ---: | ---: |
| Shallow | Groove | 5.95825 | 0.03017 | 1.09563 |
| Deep | Cleft | 5.95825 | 0.12067 | 1.09563 |
| Equal depth and width at midpoint | Unresolved | 6.04370 | 0.06136 | 1.12925 |

The cut positions differ from the previously supplied ones. Each
new pair conserves the original volume and its terminal witnesses
reach the original mouth. Each far-end support has positive volume
and lies farther toward the end wall than its earlier counterpart.
Its measured volume is accordingly smaller. Blocking a selected
patch does not recover either whole end support as a separate
connected piece. The three open trenches have no new enclosed
descendants at the two sampled larger radii.

## Find an enclosed interior before proposing its boundary

Compare the same mesh at radii of 0.9375, 1.09375 and 1.25 Å. A
point in a larger-probe region identifies its parent at a smaller
probe because the larger free set is included in the smaller one.
When one or more descendants lose their openings and the course
stays open, use the enclosed descendants to propose transverse
sections at source atom layers. A bad proposal leaves a bypass or
fails to isolate the expected interior at the base probe. A valid
plane has a free patch at the base probe, is completely blocked at
the larger probe and has a connected surviving region beyond it.

Compare each plane and the exact volume intervals with the earlier
[lateral and paired study](../trench_and_recess/recess_lineage.md).
The paired comparison follows both interiors through the same open
parent, including their common mouth and equal volumes.

| Control | Recovered sections | Free volume per recess at 0.9375 Å (Å³) | Free volume per recess at 1.25 Å (Å³) |
| --- | --- | ---: | ---: |
| Lateral | $y=5$ Å | 80.295 | 48.043 |
| Paired | $x=-10$ Å and $x=10$ Å | 80.295 | 48.043 |

All three inferred sections coincide with their earlier reference
planes, and their volume intervals agree. At 1.25 Å the blocked
sections leave one or two finite enclosed descendants. At 0.9375 Å
their two or three cut-defined pieces recover the entire parent,
with the only mouth on the common exposed approach.

## Scope of the inference

The end-wall bounds depend on the regular, axis-aligned sphere grids
and the single planar mouth of these fixtures. The neck proposals
are limited to the atomic layers along its two tangents. A scan
with no newly enclosed descendant only supplies evidence at the
sampled radii. The [deep trench](whole_shape_admission.md#the-deep-trench-can-trap-a-larger-probe)
also has a verified enclosure at 3.90625 Å. Its large-probe result
concerns a different radius range than the terminal fit comparison.
The detected sections and retained volumes are study outputs.
Whole-feature names and child registration require a wider transfer.

## Reproduce the experiment

The receipts contain the original capture keys, the selected planes,
the point or inclusion witnesses, and the public checks of their
volumes and openings. The experiment uses strict Python DFND,
SciPy/Qhull and one worker.

- {download}`Shallow trench <trench_end_inference_shallow_v1.json.gz>`
- {download}`Deep trench <trench_end_inference_deep_v1.json.gz>`
- {download}`Equal depth and width <trench_end_inference_boundary_v1.json.gz>`
- {download}`Lateral recess <trench_end_inference_lateral_v1.json.gz>`
- {download}`Paired recesses <trench_end_inference_paired_v1.json.gz>`

```bash
out=$(mktemp -d)
for case in shallow deep boundary lateral paired; do
    python -m devtools.benchlab.trench_end_inference "$case" "$out/$case.json.gz"
done
```

# Wet morphology controls

An opening describes how a probe can reach the exterior. Depth,
facing walls and persistence over probe radii describe different
properties of the volume behind that opening. This study compares
those measurements on idealized atomic geometries and follows the
same findings into `Topography`.

## Recover a deep course

In the [deep bent cut](../deep_bent_depression/index.md) at a probe
radius of 1.4 Å, infer a route on a section 0.7 Å below the mouth.
Translate it down to 14 Å below the mouth. Each segment sweeps
a rectangle between the two levels. Exact distances from the atomic
centers to each entire rectangle establish clearance, and the
rectangles stay inside the center hull. The minimum squared-distance
margin beyond the expanded atomic balls is 0.033041 nm². At each
level, the projected route covers at least 97.4% of each construction
leg within one probe radius. The construction legs are used to score
the route after recovery. The certificate covers the swept ribbon
and this probe radius. It gives a family of feasible routes through
the bend.

## Measure local depth and facing walls

The five controls remove lattice sites from a box of argon-sized
spheres spaced at 3.125 Å. The probe radii are 1.4 and 1.6 Å.
Use strips specified by the construction. For each strip, bound
the vertical depth from the roof to contact with the floor and
the transverse width between the banks at half that depth. A
positive-volume prism and its entire vertical continuation to the
roof clear every expanded atom. DFND assigns the prism vertices to
the same open component, with `POC-1` and `MOU-1` in the public result.

| Geometry | Design | Depth / width at 1.4 Å | Local shape in the trial |
| --- | --- | ---: | --- |
| Wide cut | Same floor as the narrow cut, wider bank separation | 0.66–0.79 | Groove candidate |
| Narrow cut | Same floor as the wide cut, closer banks | 1.20–1.62 | Cleft candidate |
| Compact well | Same depth and width bounds as the narrow cut on the checked strip, limited longitudinal extent | 1.20–1.62 | Unresolved |
| Transitional cut | Depth and width ranges overlap | 0.79–1.10 | Unresolved |
| Stepped floor | Shallow strip and deep strip in one connected feature | 0.38–0.57 / 1.20–1.62 | Groove and cleft candidates on separate strips |

The trial requires paired banks to persist along a strip longer than
its upper width bound. It proposes a groove when the depth lies below
the width and a cleft when the depth exceeds the width. Overlapping
intervals or insufficient longitudinal support leave the shape
unresolved. Both radii give the same trial decisions on these fixed
strips. The shallow and deep supports of the stepped floor are at
$x \in [-13.75,-4.375]$ Å and $x \in [4.375,13.75]$ Å respectively.
Their common parent illustrates why a single label based on an
average can hide meaningful variation.

The [strip coverage experiment](strip_coverage.md) asks how far
those measurements extend. The two long cuts have almost identical
volume coverage and different shapes. Even a compact well can give
high coverage when the strip is extended towards its end walls.

A separate four-sphere experiment uses identical spheres and
an identical observation box, with banks aligned or staggered
along the course. The aligned spheres give a common paired length
of 11.56 Å at 1.4 Å. Staggering removes the overlap entirely.
The spheres preserve their areas and normal distributions.
The relative positions of the two banks provide the evidence
that the walls face each other locally.

## Track enclosed volume across probe radii

Replay the [matched well pair](../matched_well_collar/volume_partition.md)
and trace larger-probe regions back to each original `Pocket` through
the radius tree. Compare the public open and enclosed volumes with
independent geometric bounds. Each fraction uses its own well's
initial available volume at 0.9375 Å as the denominator.

| Probe | Uniform well | Collared well |
| ---: | --- | --- |
| 1.171875 Å | 0% enclosed, surviving volume still open | 18.72% enclosed, one enclosed descendant |
| 1.328125 Å | 3.56% enclosed, two enclosed descendants | 2.73% enclosed, two enclosed descendants |

The [deep bent cut](../curved_groove/wall_extent.md) supplies a separate
scale control. At 5.851 Å it completely encloses the remaining probe
centers, which account for only 0.02362% of the original fitting
volume. The well and cut results motivate measuring enclosure against
the original support and checking the radius range over which it
survives. The sampled radii give neither continuous persistence
bounds nor a universal Pocket criterion.

## Read the evidence through Topography

The deep route is checked with `get_feature_route_clearance` on
`POC-1`. Trusted local save and readback preserve that route, `MOU-1`,
limiting atom indices in the source system and the support records
under a different unit policy. Use the capture key with an ID when
following a finding across radii.

The [buried axial tube](../two_chamber_tube/buried_split.md) gives
a positive control for public child registration. At 2.15 Å
`register_axial_chambers` registers two certified chambers under
`CHA-1`. Both keep distinct spatial supports and each retains its
`part_of` relation, associated mouth, portal and volume bounds
after readback. See [reading Topography](../../../user/reading_topography.md)
for the public workflow. The stepped-floor shape evidence stays
attached to the measured strips in BenchLab.

The current DFND catalogue yields `Pocket` and `Mouth` for the new
cut controls. Before using the trial to refine that catalogue,
qualify automatic choice of local supports on folded and curved
openings and measure the extent and persistence of enclosed
regions on further independent geometries.

The [support-selection follow-up](local_support_selection.md)
checks inferred courses and wall spans and certifies fixed
enclosed volumes in the matched wells.

```{toctree}
:hidden:

strip_coverage
local_support_selection
local_shape_and_closure
shape_stability
folded_and_covered_transfer
parent_shape_observations
shape_and_escape
fold_and_roof_escape
local_atom_roles
```

The [local shape and closure study](local_shape_and_closure.md)
measures depth and width on the inferred courses and checks a
two-lobe feature whose left lobe becomes enclosed while its
right lobe stays open.

The [stability study](shape_stability.md) compares the admitted
shape locations across probe radii and interior sections.
The [folded and covered transfer](folded_and_covered_transfer.md)
applies the same support comparison to oblique, folded and
partly covered openings.
The [parent shape reader](parent_shape_observations.md) checks
how those observations follow their captured feature and mouth
through a local save and readback.
The [shape and escape study](shape_and_escape.md) shows where a
larger probe becomes trapped and how eight openings can belong
to different sets of features.
The [fold and roof study](fold_and_roof_escape.md) shows how a probe
can escape around a bend and where two nearby positions become trapped.
The [local atom roles study](local_atom_roles.md) follows source
atoms on the deep stepped span and below the covered roof.

## Reproduce the study

Run in the TopoMT development environment from the repository root.
The study uses SciPy/Qhull and the strict Python backend with one worker.

```bash
python -m devtools.benchlab.wet_morphology_controls /tmp/controls_v1.json.gz
python -m devtools.benchlab.wet_route_and_lineage /tmp/route_and_lineage_v1.json.gz
```

Download the {download}`five geometry controls <controls_v1.json.gz>` and
the {download}`route, radius lineage and saved readback <route_and_lineage_v1.json.gz>`.
The receipts keep the rational bounds and the scoped public IDs.

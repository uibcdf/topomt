# Admission of a dry relief record and a projected interface

This delivery implements a bounded slice of
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38). It follows
the [static route](../topography_implementation_route.md) and the
existing [spatial reference contract](../topography_spatial_support.md).

## Dry relief evidence

The [dry admission replay](../../devtools/benchlab/dry_relief_admission.py)
receives the exact grouped volume and the competing tip
hypotheses from the [checked folded control](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/competing_relief.md).
It preserves group source atoms, each candidate's volume, their
overlap and the unassigned volume. The group has volume $5/6$ nm³,
and the individual outcome is unresolved. Saving and reading under
a different unit policy preserves the record. A foreign capture with
the same numerical result key cannot reuse it. The frozen replay
remains the independent evidence for the public group assessment.

`evaluate_dry_relief` receives distinct original source indices and a
supplied positive Cartesian direction. Let $H$ be the captured center
hull and $R$ the center hull after removing the supplied group.
SciPy/Qhull proposes the supporting planes of $R$. Each plane must
contain the retained centers on its inner side. Clip $H$ by all the
proposed halfspaces and require that each extreme vertex of the
intersection is a retained center. These two inclusions certify $R$.
The admitted volume is the closure of $H\setminus R$. Its clips on
original tetrahedra have disjoint interiors and must sum to the exact
hull difference before any dry qualification.

The selected centers project strictly within the retained
footprint and each lies outside an outward-facing reference plane.
All displaced planes face the supplied direction. The open exterior
clips must form one connected volume via overlaps with nonempty
interior. Every positive-volume carrier must belong to one dry
bank under positive-area adjacency. Other carriers can be wet,
including neighbors that share a shore with the cap. A positive-volume
carrier with any wet region yields `wet_carrier`. Tests of partial
occupation inside a wet carrier would require a finer qualification.
Flat, unsupported and disconnected results expose their own statuses.
When two strict subset hypotheses are supplied, each
uses its own retained hull. Their overlapping and uncovered volumes
remain explicit. `complete_fixed_partition` certifies a disjoint
cover for the supplied pair.

`register_dry_relief` admits the whole volume as a `Protrusion` with
`dry_relief_volume` support. The key identifies the group, direction
and displaced planes within its `SpatialContext`. Registration with
the same support and hypotheses is idempotent. Changing the saved
hypotheses requires removing the old registration. Independent
evaluation supports additional alternatives without editing the
registered record. Rename, copy and trusted restore retain the
measurement. Removal and generic replacement drop the live
measurement. Older pickles initialize an empty relief registry.

The [public relief example](../../docs/content/user/reading_topography.md#register-a-dry-relief)
reads the admitted group by feature ID. The
[local dry control](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/local_dry_relief.md)
certifies all six cap carriers independently and compares a second
query with an analytically free point strictly inside the cap.

### Directional candidate discovery

The two [catalogue spikes](catalogue_relief_interfaces_2027_01_01.md#tip-geometry-and-the-retained-reference)
exercise the rank requirement on an exposed tip. At 1.4 Å both
support an open wet region. At 4 Å both are dry. Removing the tip
at either radius leaves the same rank-two reference triangle.

`discover_dry_reliefs` takes a positive Cartesian axis. Starting
from the exposed center hull, identify sites on outward planes with a
positive axial component whose projections lie strictly inside the
hull footprint. Remove these sites together to certify a retained
rim. An interior roof site is a seed when it lies outside an
upward plane of that rim. Connected seeds share upward hull triangles.
An omitted coplanar site can participate when exact incidence places
it on such a triangle. The retained reference must be full-dimensional.

Each group is then independently evaluated against the hull rebuilt
by removing that group, using the same dry qualification as explicit
registration. Results retain `wet_carrier` or `disconnected` when
encountered. For a collinear projected group with two distinct
extrema, assess the two extremal singleton hypotheses. Their overlap
and uncovered volumes remain on the group. For two measured groups
sharing a carrier, measure their intersection by inclusion and
exclusion of their retained hulls. Keep a positive intersection as
evidence without assigning it to either group.

The search is opt-in and leaves the feature registry unchanged.
The [directional controls](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md)
distinguish a flat envelope, two cases of competing subsets, and
two disjoint caps with exact independent volumes. The same study
[checks direction and local resampling](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md#change-the-viewing-direction-and-nearby-samples)
against analytic sections. Equal volumes can have different boundaries.
Matching boundaries can have different source atoms and tetrahedra.

`DryReliefAssessment.compare_extent` compares two admitted volumes
in their stored nm coordinates. Each saved carrier piece is convex.
Filter piece pairs by their exact axis bounds, then clip each
surviving first piece by the supporting planes of the second.
In each captured extent the original pieces have disjoint
interiors, so the sum over all piece pairs gives the exact
intersection across meshes. The report preserves each context and
the common, one-sided and symmetric-difference volumes. Use already
aligned captures when the input occurrences differ.

The [tilted cap and cross-mesh controls](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md#compare-qualified-extents-in-three-dimensions)
check two directions of the same relief, a resampled extent with
zero volume difference, a displacement at equal volume and a
nested larger support.

`DryReliefDiscovery.compare_candidates` takes two views of the
same captured query. First skip pairs with disjoint carrier IDs in
that common mesh. Then compare the captured polyhedral extents and
retain every positive intersection in a graph with a side for each
view. A connected group may contain several candidates on either
side. The report preserves measured candidates without a link and
unqualified candidates separately. A view with an unsupported
reference cannot qualify a comparison. The
[two-cap controls](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md#follow-several-relief-candidates-across-views)
recover either two equivalent pairs or one pair with a measured
unmatched cap, depending on the visibility of the steeper face.

## Molecular participants and explicit admission

The [seven frozen interface controls](catalogue_relief_interfaces_2027_01_01.md#participant-walls-and-dry-bridges)
cover split and fused banks, adjacent pairs with a common participant,
and exact per-participant wall attribution on a void and a pocket.

Call `declare_interface` with two nonempty disjoint MolSysMT
selections. Resolve both on the retained selected frame, map them
to original source rows, and deduplicate declarations by resolved
members and occurrence. The declaration contains immutable
endpoints and a frame. Swapping the selection order keeps the ID.
Its origin is `declared` and it is independent of the DFND bank flag.

`evaluate_projected_interface` qualifies the projected overlap of
two convex participant footprints on distinct planes perpendicular
to a supplied normal. Each footprint is the convex hull of the
selected atom centers on its plane. It needs positive area.
Convex hulls fill gaps between sampled centers.
The [footprint gap control](../../docs/content/benchlab/synthetic/local_polygonal_interface/footprint_gap.md)
measures this difference against two supplied disjoint rectangles.
Optional `subfootprints` selections partition all declared atoms
into groups belonging to one participant each. The groups on one
side must share a plane perpendicular to the supplied normal.
Each group contributes its convex footprint. Intersect each
projected footprint of one participant with each footprint of the
other. The union of these pair intersections gives the support.
An exact polygon difference along each clipping edge removes
already covered interior before adding the next polygon. Retain
the resulting convex parts with disjoint interiors.
Use a Cartesian axis name or a vector. The vector reduces to a
primitive unoriented integer direction in the captured coordinate frame.
The overlap is an exact polygon intersection at the perpendicular
midplane. Its clipped sections must cover it with disjoint interiors.
Qualify the original tetrahedra with positive-area sections as dry
and require them to belong to a single bank under positive-area
adjacency. The full capture can include wet regions and atoms outside
the participant selections. A spectator that supports a tetrahedron
retains only its support role unless selected as a participant.

When a shared face lies on the midplane, its negative-side cell
supplies the counted section. The plane orientation is the one
induced by the counterclockwise polygon in the retained ordered
coordinate axes. The positive-side cell can qualify as
an `opposite_face_contacts` record. It still has to pass dry admission.
The separate record preserves both incidences with a single area.
For the inclusive limit, compare the exact squared gap to the square
of the supplied length after unit conversion. The area and gap
squares are rational even when their square roots are irrational.

| Assessment | Projected geometry | Admitted area and support |
| --- | --- | --- |
| `measured` | Positive overlap within the gap limit | Exact squared area in nm⁴ and immutable two-dimensional support |
| `zero_area` | Edge or point within the gap limit | Zero area and no registered support |
| `empty` | Empty overlap within the gap limit | Absent patch area |
| `gap_excluded` | Separation exceeds the limit, with projection retained | Absent patch area |
| `unsupported_geometry` | Input is outside the qualified geometric scope | Absent patch area |
| `wet_carrier` | A cell with a wet region meets the overlap in positive area | The polygon and wet carrier IDs remain available. The admitted area and support are absent. |

The exact squared area is the squared magnitude of the sum of the
oriented area vectors of the projected parts. The dry-section cover
can record several pieces from the same carrier. A multipart
projection keeps its geometry in `polygons_nm`. The original
`polygon_nm` still addresses a single polygon and earlier saved
records expose it through both read paths.

`ProjectedInterfaceAssessment.get_footprint_topology` works on a
positive-area projection. Split each polygon side at incident vertices
of the other parts before building the planar subdivision. Closed
components join through vertices or segments. Area components use
shared segments of positive length. With `V` vertices, `E` split
edges and `F` filled parts, the hole count is the number of closed
components minus `V - E + F`. This also applies when two disjoint
interiors meet at a point. Read the result for the projected geometry
even if the gap or wet-carrier gate withheld physical support.
The [four planar controls](../../docs/content/benchlab/synthetic/local_polygonal_interface/footprint_topology.md)
distinguish separated components, shared segments, point contact
and a genuine bounded hole.

`get_footprint_boundaries` uses the same split edges. Discard edges
shared across filled parts and direct each remaining edge with
the filled area on its left in the retained planar axes. At each
vertex use the next counterclockwise ray from the reversed incoming
edge to continue around the complement. This exact angular order
retains repeated vertices at point contacts. Clockwise walks
identify bounded complement regions. A counterclockwise walk
strictly inside a bounded region is assigned to the innermost
containing hole, using a segment midpoint and exact winding.
Compute each area vector from its boundary and island walks.
The boundary routine checks the number of recovered holes against
the Euler count. Hole geometry belongs to the projected plane.

`register_projected_interface` evaluates that bounded request and
admits only its positive-area support. It creates a mixed
`Interface` and exposes the saved assessment by the current
feature ID. The associated atoms describe participant footprints.
The area describes the geometric projection. Solvent-accessible area
and cavity volume use separate measurements. The support key uses the
association, canonical normal and exact polygon. Cartesian directions
retain the original axis-based keys.
The union uses a separate key including the canonical source atom
grouping and its exact projection parts. Changing the input order of
the same selections preserves that grouping and key.
The source occurrence, mesh, probe and result remain in
`SpatialContext`. The operation leaves native interface flags and
other feature families unchanged. The
[local control](../../docs/content/benchlab/synthetic/local_polygonal_interface/index.md)
checks triangular footprints, spectator support and both sides of
a coincident face against exact witnesses.

## Local wet-wall contact

Use captured `shared_faces` connectivity and `positive_area` dry adjacency.
Choose one wet feature, one structural shore piece and one incident local
region. Reuse the strict local beach calculation. Its `reached` result
certifies an interior point of the shore and a point inside the neighboring
dry tetrahedron at a single admissible center placement. Separate the
other decision states and reach from a different carrier of the feature.

For probe center $x$, shore point $q$ and probe radius $r$, use the
positive clearance bound $(r^2-\|x-q\|^2)/(2r)$. The certified disk radius
is the minimum of that bound and half the distance to the closest polygon
side line. Both bounds are applied in squared rational units. The exact
disk area is π times the stored squared radius. This is a conservative
subset of the covered shore for this placement. The curved wall, total
beach area and molecular participant surface have separate measurements.

`register_wet_wall_contact` returns a typed `reaches_shore` relation only
after finding the dry carrier in one captured dry bank. The wet support and
shore disk share the original source, frame, mesh and radius. The stored
carrier atom IDs describe structural support. `get_wet_wall_contacts`
reads the saved relations without re-evaluating the geometry. A rename
updates the feature endpoint and a replacement or removal drops its
registrations. Repeated registration of the same pair reuses the record.

See the [independent controls](../../docs/content/benchlab/synthetic/local_exits_and_walls.md#register-a-local-wet-wall-contact)
for reached, threshold, gap and remote-only cases. The shared-carrier test
checks two different wet parents facing the same structural polygon.

## Registry lifecycle

Reusing a captured patch returns its existing feature ID. Its
immutable admission record retains the original maximum gap.
A failed measurement or registration leaves the declaration and
feature registry intact. Rename moves the patch evidence with its
feature. Removal or replacement clears the admission evidence
while preserving the declaration. Removing a declaration requires
removing its registered patches first. Ordinary feature addition
cannot attach this support by copying an ID or a feature object.

`InterfaceRealization` is the typed `realizes` relation from a
registered feature ID to its `InterfaceAssociation`. The relation
retains the same immutable patch and spatial support as the registry.
It checks the association ID, source occurrence, frame, query
context and admitted support kind. The getters by feature ID and
association ID derive relations from the existing patch entries.
An association without a realized patch returns an empty tuple.

Both copy modes own independent dictionaries for declarations and
patches. The records they share are immutable. Trusted pickle
readback preserves exact nm coordinates, squared areas and source
identities. Captures saved before interface registration initialize
empty registries. Earlier Cartesian records retain their axis, exact
gap and area and recover the corresponding squares. A different source
occurrence creates its own association ID even if the calculations agree.

The [reader example](../../docs/content/user/reading_topography.md#register-a-projected-interface)
executes the full explicit route on the captured planar fixture.
Tests cover positive patches in both coordinate and oblique planes,
line, point, empty and gap controls, a wrong normal, unit readback,
independent capture, replacement and removal. The projected analysis records the completed TopoMT
component analysis through optional Ackredit, including saved
readback of those references. A getter reads the stored result.

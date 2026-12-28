# Spatial support for Topography findings

Decision for [TopoMT #37](https://git.uibcdf.org/MolI/topomt/issues/37).
This Python contract covers a strict DFND wet feature, its Mouths, the two
certified axial chamber motifs, and the original Pocketeer pocket adapter.

## Records

`Topography.get_feature_spatial_support(feature_id)` returns an immutable
`SpatialSupport` or `UnavailableSpatialSupport`. The display ID addresses the
registry entry. It does not form part of the spatial reference. The types
live in `topomt.topography.spatial_support`.

| Record | Required information | Meaning |
| --- | --- | --- |
| `SpatialContext` | Input `source_id`, original `structure_index`, `geometry_key`, `result_key`, `probe_radius_nm` | A captured input occurrence, actual subdivision and probe query. Read the captured atom order, selection, transform and units through `Topography.input_context`. Keys are opaque and source-scoped. |
| `SpatialSupport` | Method, context, kind, support key | A recovered support definition with `status='available'`. A probe-center region has dimension 3. A free opening patch has dimension 2. The legacy feature dimensions serve separate catalogue purposes. |
| `projected_interface_patch` | Two-dimensional support of an explicitly admitted projected interface | The association, canonical normal and exact projected geometry identify the support. An explicit union also records its source subfootprint groups. The result context binds all local dry sections and their coincident-face evidence. |
| `dry_relief_volume` | Three-dimensional support of a qualified whole-group Protrusion | The original source indices, supplied direction and displaced reference planes identify the support. The captured context binds the dry carriers. |
| `UnavailableSpatialSupport` | Reason and, where supplied, provider method, run and original record ID | `status='unavailable'`. `not_captured` covers unadopted or unbound entries. `region_not_recoverable` describes the original Pocketeer output. The original sphere records and reported voxel-estimated volume remain usable under their provider definitions. |

Available identifies a captured mathematical support. Computing its measure,
sampling its interior, or reconstructing a portable surface is a separate
operation. A computed zero belongs to that operation's result. Provider runtime
availability belongs to the provider execution route. This query does not run a
provider, calculate a measurement, or import an optional engine.

Strict DFND region and opening keys are bound by the native receiver. The
geometry key includes the subdivision as well as the captured atom/radius
substrate. A reprobe on that mesh keeps its geometry key and source occurrence
and gets a new result key. Filters, labels, and later classification annotations
are excluded from the spatial identity. Equal lining atom sets or equal volume
intervals do not establish equal supports. Independently captured inputs have
distinct occurrence IDs even when their geometry and query keys agree.

Each certified chamber in a [registered axial chain](DFND/registered_axial_chambers.md#registering-the-complete-chain)
has a spatial reference in its channel's context. The original two motifs
also return `spatial_support` directly. The key describes the parent region
intersected with one oriented, reduced exact half-space for an end room
or two ordered half-spaces for an interior room. The joint partition must
certify one connected part there. The key is independent of display labels,
local partition IDs and clipped volume estimates. Siblings can share native
region IDs across a plane. Each receipt belongs to its captured probe.

## Ownership and compatibility

`Topography.features` is a read-only mapping. Existing registry methods own
writes. The receiving route stores support when admitting the feature. Public
`add_feature` receives no certified support, even for a detached feature with
matching IDs or editable legacy provenance attributes. Rename moves the stored
association. Removal or replacement drops it, while previously returned records
remain historical. Both copy modes preserve the captured record with independent
registries. Existing Python pickle restores the records when present. Older
pickles without support records declare `not_captured`.

The [chamber snapshot example](../docs/content/user/reading_topography.md#save-the-chamber-evaluation-with-its-capture)
checks same-environment readback of an ambiguous evaluation from a
captured Channel. The saved source, mesh, result and registry IDs still
address the same spatial support. Save the query coordinates in nm and
the common, possible and disputed bounds in nm³. Reconstruct query
quantities using the active unit registry on readback. Pickled quantity
objects may carry a different registry, even in the same process.
The replay under a pm unit policy recovers the same alternatives,
mouths, support membership and independent volume enclosures.

The established Mapping, native DFND data and provider output types remain
available. Feature convenience attributes still allow editing. Such edits
cannot rewrite the support record. The new types are an additive Python read
contract. Opaque keys are scoped to the method's support definition. This is
not a versioned portable interchange format, a cross-version pickle promise or
a cross-source correspondence mechanism.

## Interface associations

The [projected interface admission](DFND/relief_and_interface_admission.md)
adds a participant-association namespace. A declaration binds
captured selections. The registered feature references a
positive-area realization through its own spatial support.

## Containment

The axial evidence connects each clipped extent to its channel spatially.
[TopoMT #38](https://git.uibcdf.org/MolI/topomt/issues/38) owns a registered
`part_of` relation and its typed endpoints, acyclicity, and lifecycle. This
support contract binds the endpoints of the
[certified axial registration](DFND/registered_axial_chambers.md). Removing a
registered chamber discards its live support; the channel or referenced Mouth
can be removed or replaced after deleting the dependent chamber entries.

For the bounded chamber case, prove the directed containment from the
connected half-space intersection, the retained parent support, and the
original mouth and portal incidences. Matching contexts is necessary for
admission. A copied support key, an overlapping atom list, or equal region
IDs cannot replace that containment evidence. A chamber in this example is
open to its terminal Mouth at the captured probe. A closed result from a
larger reprobe belongs to a different query and cannot supply the child.

Use the two matched-ring captures to test the relation, including the native
region shared by both clipped chambers. Reject unsupported endpoints, distinct
source occurrences with identical numerical keys, mismatched probes and
stale support after replacement. Check that renaming and copying preserve
the evidence and that removing an endpoint follows the registry's declared
policy. Keep the legacy Mouth links and the chamber containment semantics
individually queryable.

## Verification

The [focused guard](../tests/test_topography_spatial_support.py) failed
before implementation and passes at `aea82d4f`. It uses both tube capture
variants across the native chamber and support panels, a synthetic selected
trajectory with distinct frames, and the saved original Pocketeer 2PK4 run.
The checks cover equal lining with different openings, reporting-filter
identity, new source occurrences, probe/mesh reuse, immutable references,
registry copy/rename/replace/removal and old pickle state. The original
Pocketeer control retains 44 alpha spheres and its run and volume while the
neutral region reference remains unavailable.

The serial panels pass 124 tests in `MolI_dev@3.14`, including the
individual reader examples and the complete reading page. The broad run
reached its time limit with the reading page still running. That test
passed in isolation in 107.21 s. Ruff, the two developer indexes and mypy
on the four directly scoped modules pass. The native API's wider mypy check
reports 18 pre-existing diagnostics, against 19 in the baseline shadow file.
The strict documentation build at `aea82d4f` verifies 549 pages and 240,305
local links with notebook execution off. This is source-development evidence
for the captured support slice of #37.

---
summary: Adopt explicit Topography analysis context and spatial support.
issue: uibcdf/topomt#60
status: partial
opened: 2026-09-30
closed:
severity: high
verification: measured
area: [topography, dfnd, input]
guard: tests/test_dfnd_geometry_snapshot.py
normative: devguide/topography_conceptual_contract.md
blocked_by: []
supersedes: []
---

# Topography analysis context and spatial support adoption

## What

Adopt the public context/support contract decided in #59 while preserving
existing Mapping, feature imports and honest incomplete-provider results.
The governing requirements remain in #60 and the implementation route.

## How

The first native numeric ownership slice is implemented and measured in
[the snapshot checkpoint](../DFND/checkpoint_geometry_snapshots_2026_10_01.md).
Mutable coordinate/radius/map inputs cannot retarget an existing network;
cached arrays and public numerical views are protected, and probe queries share
their geometry. The guard above protects only that delivered slice.

The subsequent [input-context slice](../topography_input_context.md) retains
selected single-frame molecular input through MolSysMT, explicit source atom
maps, quantity-valued coordinates/radii and source occurrence namespaces.
`tests/test_dfnd_input_context.py` and `tests/test_topography_input_binding.py`
guard live input edits, historical recovery, copy/restoration, source rebinding
and native source/local label conversion. Standalone validation lives in
`tests/test_topography_input_context.py`. This delivery remains partial;
neutral support, complete method/source provenance and registry write migration
are not covered by these input guards.

**26 December 2026.** The [atom-order control](../topography_input_context.md#molecular-atom-order)
under [Forgejo #37](https://git.uibcdf.org/MolI/topomt/issues/37)
aligns the selected molecular geometry and native extraction with
hydrogens included. The tie regression checks both policies and keeps
the requested selection separate from the resolved map.

The later #146 three-case public receiving confirms actual classes, registry
filters, Mouth relations, input/source mappings, raw-support identity and
reporting behavior on adopted BenchLab inputs. It does not establish neutral
public support/availability or complete classification provenance. The subsequent three-case public audit reconciles the runtime `neutral` shape
with the public `ShapeType` Literal and guards the actual Percolating result
in `tests/test_benchlab_public_topography.py`. Native residence/component-side
neighbor filters are separated under #176 without changing the old selector.
`tests/test_three_case_public_contract.py` checks recoverable source-mapped
resident/connector/bank supports, coast incidence and carrier areas, graph-depth
context and catalog/parent relations; these remain native receiving contracts.
The broader neutral support/availability and versioned public Topography
interchange gates remain open. Existing source-bound native pickle restoration
is not such a format.

The [spatial support slice](../topography_spatial_support.md) implements the
first typed neutral references on strict DFND regions and Mouths, and on the
two clipped axial chamber motifs. The committed original Pocketeer fixture
retains its original run, measurements and alpha spheres with an explicit
unavailable region reference. Registry membership is read-only through
`features` and support follows the validated registry lifecycle. The new guard
is `tests/test_topography_spatial_support.py`. This slice leaves general
support operations, classification provenance and versioned interchange open.

## Why

Cached geometry, source identity and recoverable support must describe the
same input even if its live molecular system subsequently changes.

## What was refuted

Freezing configuration objects alone does not protect arrays. A NumPy read-only
flag on a mutable buffer can be re-enabled. Duplicating full geometry per probe
is unnecessary; exact support recovery does not imply exact physical volume.

## Scope and exclusions

This gate includes source/frame/selection/map context, snapshot ownership,
public mutation paths, neutral support/availability and native plus incomplete
provider examples. It excludes #61 participants, #62 occupancy, #63 provider
admission inventory and scientific precision/reference gates #75/#76.

## Acceptance criteria

The [feature extent comparison](../../docs/content/user/feature_extent.md)
now accepts an explicitly measured disjoint partition and a named reference
from any engine. A selection declares its support key. The comparison retains
the spatial unit, missed and excess measures and dimensionless fractions
with their bounds. The [five gate states](dfnd_channel_junctions.md#comparing-the-spatial-extent-of-the-five-gate-states)
use certified regional volumes. Automatic construction of comparable
partitions from arbitrary features and providers remains with this proposal.

Retain the complete issue acceptance criteria. Extend availability to named
geometry operations, qualify additional producer definitions and keep their
classification derivations distinct from support. Review remaining legacy
mutation surfaces before treating this contextual read boundary as a general
public registry and interchange guarantee.

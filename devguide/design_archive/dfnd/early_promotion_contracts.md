# Early promotion contracts

Archived excerpts from the pre-consolidation tree at `8f4ede5ac94bcdb361be7cba12fd736ae6788119`. The [current object model](../../DFND/object_model.md) specifies the native and public boundaries.

Source file `devguide/DFND/abstract_contract.md`.

### 1.7. Topography Layer

- `TopographyFeature`: general semantic output object.
- `ConcavityFeature`: enriched Topography object derived from a
  `Component`.
- `ConvexityFeature`: future enriched object derived mainly from dry motifs.
- `BoundaryFeature`: future enriched object derived from boundary or interface
  descriptors such as mouths, rims, or necks.
- `MixedFeature`: future enriched object for walls, separators, lining regions,
  and other features that are neither purely concave nor purely convex.
- `Void`, `SurfaceConcavity`, `Pocket`, and `Channel`: public feature families
  derived from the corresponding component families.
- `Mouth`: geometric descriptor derived from an `ExternalLink`, not a primary
  DFND decomposition object.

Source file `devguide/DFND/abstract_contract.md`.

## 4. Raw Objects to Features

Raw DFND objects are graph or interface objects. Features are enriched
topographic objects.

```text
Component
    transit nodes
    transit edges
    external links
    residence regions
    family

ResidenceRegion
    resident nodes
    resident volume metrics

DryComponent
    dry nodes
    dry edges
    dry interfaces
    face depth
    dry interface signatures

ConcavityFeature
    component
    atoms and residues
    metrics
    geometric realizations
    derived mouth descriptors
    motifs
    morphology labels
    dynamic labels
    functional annotations

ConvexityFeature / BoundaryFeature / MixedFeature
    dry motifs or boundary descriptors
    atoms and residues
    metrics
    geometric realizations
    morphology labels
    dynamic labels
    functional annotations
```

The public API may expose simplified feature objects, but raw records must
preserve component-level, dry-component-level, and interface-level provenance.

## 5. Mouth Status

`Mouth` is not a primitive for primary component classification.

```text
ExternalLink = DFN primitive
Mouth = geometric realization of an ExternalLink
```

Possible API choices:

- expose `ExternalLink` as the primary record and derive `Mouth` when geometry
  is requested;
- expose `Mouth` as a descriptor object attached to an `ExternalLink`;
- keep `Mouth` as a compatibility alias only after the component semantics are
  stable.

The first implementation should prioritize `ExternalLink` records.

Source file `devguide/DFND/api_contract_v1.md`.

## 2. Public Feature Mapping

The v1 public `Topography` view exposes only compatibility concavity features:

| DFND family | Public TopoMT feature |
| --- | --- |
| `void` | `Void` |
| `pocket` | `Pocket` |
| `channel` | `Channel` |

`channel` is the raw topological name. `Channel` is the
current public shorthand used by the compatibility TopoMT view.

## 3. Provisional Records

The following DFND wet components remain raw/provisional in v1 and are not converted to
public `Topography` features yet:

- `surface_concavity`
- `nonresident_passage`
- `degenerate_subprobe`
- dry components and dry motifs

These raw records are not exposed as direct properties on `Topography` but
are fully accessible through `topography.dfnd.raw['wet_components']` and the direct
`dfnd(...)` output dictionary.

This avoids promoting names whose biological or geometric interpretation is
still under validation, while preserving the complete audit trail.

## 4. Guaranteed Public Feature Fields

Every DFND feature exposed through `get_topography(method='dfnd')` must provide:

- `source`
- `source_id`
- `family`
- `atom_indices`
- `tetrahedron_indices`
- `resident_tetrahedron_indices`
- `transit_connector_tetrahedron_indices`
- `center`
- `volume_topological_resident`
- `volume_solvent_estimate`
- `n_mouths`
- `mouth_area`
- `mouths`
- `mouth_face_clusters`
- `flags`
- `raw_record`

`source` is always `dfnd`. For promoted parent concavity features, `source_id`
is the contextual `component_key` defined in
[`component_identity_contract.md`](../../DFND/component_identity_contract.md). A promoted
mouth uses its contextual `external_link_key` as its own `source_id` and carries
`parent_component_key` to identify its parent component context. Neither field is
temporal identity.

Every promoted DFND `Mouth` must also expose the source external-link
provenance and gate metrics: `external_link_id`, `external_link_key`,
`external_link_support_key`, `external_link_record`, `face_ids`,
`tetrahedron_ids`, `faces`, `flags`, `area`, `R_gate_min`, `R_gate_mean`, and
`R_gate_max`. `area` is a PyUnitWizard quantity in `nm**2`; gate radii are
quantities in `nm`.

Source file `devguide/DFND/data_model_v1.md`.

Semantic output records or classes:

```text
TopographyFeature
ConcavityFeature
ConvexityFeature
BoundaryFeature
MixedFeature
```

> **⚠️ Superseded (2026-06).** This feature-type list predates the kernel/catalog
> refactor. The authoritative, current sheet of features by shape-type (with
> generics, refined leaves, component correspondence and motifs) is
> [`feature_catalog.md`](../../DFND/feature_catalog.md); the naming rule is
> [`taxonomy_architecture_decision.md`](../../DFND/taxonomy_architecture_decision.md).

The first implementation may use dataclasses, dictionaries, or lightweight
classes internally, but field names should follow this contract.

Source file `devguide/DFND/data_model_v1.md`.

## 9. Topography Conversion

The conversion layer is intentionally downstream.

Initial mapping:

```text
void -> Void
surface_concavity -> SurfaceConcavity, once the class exists
pocket -> Pocket
channel -> Channel or BranchedChannel only after morphology/path analysis
nonresident_passage -> raw/provisional record, not public Channel by default
degenerate_subprobe -> raw/filter record, not public Void
ExternalLink -> descriptor attached to the parent feature
Mouth -> Mouth child feature promoted from external_mouth motif
DryMotif -> candidate annotation, not public feature by default
```

Convexity, boundary, and mixed features should not be created as public objects
until dry motif rules are validated.

## 10. v1 Implementation Boundary

Must implement first:

- primitive tetrahedron and face records;
- wet/dry and permeable/non-permeable/marginal states;
- transit DFN;
- concavity-component decomposition;
- external-link clustering;
- dry graph;
- dry components;
- dry interfaces;
- face depth;
- raw output record.

Can be postponed:

- exact physical solvent volume beyond a first `volume_solvent_estimate`;
- geometric mouth descriptors;
- rim geometry;
- public convexity features;
- public boundary and mixed features;
- weighted depth;
- chamber/throat validation;
- ElastNetMT coupling.

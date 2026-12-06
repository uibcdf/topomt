# DFND API Contract v1

This contract covers DFND's raw and integrated calls. The [native object model](object_model.md) specifies source evidence and [Topography's conceptual contract](../topography_conceptual_contract.md) owns the public interpretation.

## 1. Native and integrated calls

`dfnd(...)` returns native `raw`, `wet` and `dry` records for development and validation. `get_topography(..., method='dfnd')` returns a `Topography` with admitted features and a `topography.dfnd` container for its mesh, query-specific network and raw evidence. The [executable example](../../docs/content/user/reading_topography.md) selects the shared-face policy explicitly.

## 2. Public feature mapping

See the [feature map](../../docs/content/user/feature_hierarchy_doc.md) for all methods and the [native catalogue](feature_catalog.md) for DFND predicates. Regional promotion includes `Void`, `Pocket`, `Channel` and `Percolating`, as well as supported local morphology refinements. Native opening promotion depends on the regional family. The reporting filter controls which admitted features appear.

## 3. Provisional records

Nonresident contact families, dry banks, dry motifs and provisional chamber/throat candidates retain their native evidence. A native descriptor can also be exposed on a public parent. It requires independent support and a promotion rule to become a child entry in the registry.

## 4. Fields and source identity

- Public regional features carry their type, shape, dimension, source and contextual component key as `source_id`. DFND records the source atoms, cell support, family, flags and available metrics. Consult the [identity contract](component_identity_contract.md) before comparing occurrences across queries.
- A native `Mouth` has its own feature ID, link key as `source_id`, `parent_component_key`, source atoms and face support. The link provides gate-radius quantities and, where defined, area. These boundary fields have a different meaning from regional volume. Under the shared-face policy, patch IDs can distinguish openings carried by the same face.
- Check the recorded method, query and availability for each measurement. See the [worked cases](../../docs/content/user/interpreting_results.md) and [actual receiving code](../../topomt/dfnd/api.py).

## 5. Metrics Contract

`volume_topological_resident` is a topological resident-cell volume descriptor.
It is not a solvent-excluded or CASTp-comparable physical pocket volume.

`mouth_area` is the current face-cluster area descriptor. It is useful for
internal characterization and comparison between DFND runs, but physical solvent
mouth metrics remain pending.

`volume_solvent_estimate` is the current deterministic local estimate of
empty volume inside resident tetrahedra after excluding the four local atomic
spheres of each tetrahedron. It is not an analytic sphere-tetrahedron
intersection formula and does not yet include non-local atom intrusions.

Future higher-precision physical metrics should be added with explicit names
rather than overloading existing topological fields.

## 6. Input Contract

`probe_radius`, `epsilon`, `residence_tolerance`, and
`permeability_tolerance` should be supplied as PyUnitWizard quantities. Legacy
bare floats are still accepted by the public compatibility facade, emit a
`FutureWarning`, and are interpreted as angstroms before normalization to DFND
raw nm. `DFNDData.at_probe()` follows the same compatibility rule for a bare
`probe_radius`.

The molecular input path is MolSysMT-based. `selection`, `structure_indices`,
`hydrogen_policy`, `radii_model`, `transit_policy`, and
`gate_intrusion_policy` are recorded in the raw `parameters` section for
reproducibility.

## 7. Mesh, Query, and Reporting Contract

`DFNDMeshConfig` records fields that determine the cached substrate, including
normalized-nm `epsilon`. `DFNDQuery` records only fields that can change while
reusing that substrate and stores normalized-nm lengths. Both are frozen typed
objects and expose canonicalizable `to_dict()` mappings. The existing
keyword-based API remains a compatibility facade.

`substrate_key` includes the mesh configuration. `result_key` combines that
substrate identity with `DFNDQuery`; it reuses the canonical identity machinery
in `identity.py`. Reporting filters do not affect result identity.

Raw DFND records carry `schema_version = 'dfnd.raw.nm.v2'` and a `units` mapping;
raw lengths, coordinates, areas, and volumes are bare nm/nm**2/nm**3 values.

`min_size` is currently a compatibility/reporting filter: every wet and dry
component remains in the decomposition and records whether it belongs in the
compatibility view. `sea_level` is not part of DFND. `DFNDData.at_probe()`
preserves all unspecified query and reporting fields and rejects changes to mesh
configuration.

## 8. Stability Policy

The public fields above depend on the kind of feature and on the source evidence. Raw records may contain more fields than listed here, but downstream
code should not treat provisional raw-only component families as stable public
features until they are promoted explicitly.

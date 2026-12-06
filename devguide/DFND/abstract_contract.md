# DFND Abstract Contract

The state and incidence definitions below describe the local-capacity graph. The [native object model](object_model.md) and [shared-face construction](../../docs/content/dfnd/network_and_decomposition.md) specify the region-based graph. A native family, a certified physical path, and a public feature each require their own evidence.

## 1. Object Layers

DFND separates objects by layer.

### 1.1. Geometry Layer

- `DelaunayMesh`: finite Delaunay tetrahedra, finite faces, hull faces, and
  neighbor relations.
- `Tetrahedron`: finite Delaunay simplex defined by four real atom vertices.
- `Face`: finite triangular face defined by three real atom vertices.
- `HullFace`: finite face with Delaunay neighbor `-1`.

### 1.2. Residence and Transit Layer

- `ResidenceState`: resident, non-resident, or marginal, controlled by
  `R_residence`.
- `FaceState`: permeable, non-permeable, or marginal, controlled by `R_gate`.
- `TransitState`: resident transit, transit connector, terminal contact, or
  non-transit, controlled by residence and the number of permeable contacts.

### 1.3. DFN Layer

- `DFN`: Delaunay Flow Network for one probe radius.
- `OCEAN`: virtual wet exterior root. It is not a tetrahedron and has no finite
  geometry.
- `TransitNode`: finite tetrahedron that can participate in probe movement. It
  may be resident or a non-resident transit connector.
- `TransitEdge`: connection between two transit nodes through a shared face
  with both owner incidences admitted after policy. Its capacity is shared;
  apex-dependent admission need not be. Marginality is
  diagnostic and does not trigger a second gate threshold.
- `ExternalEdge`: permeable connection from a transit node to `OCEAN` through a
  hull face.

### 1.4. Decomposition Layer

- `Component`: connected component after removing `OCEAN` and its incident
  edges from the transit graph, enriched with its residence regions, external
  links, and metadata (its topographic interpretation).
- `ResidenceRegion`: resident-node subset inside one `Component`.
- `ExternalLink`: connected cluster of external contacts between one
  `Component` and `OCEAN`.

### 1.5. Dry Layer

- `DryNode`: finite node outside the selected transit node set. This excludes
  enabled nonresident connectors and is not simply local nonresidence.
- `DryEdge`: in face mode, connection between bank nodes through a face whose
  two owner incidences are nonpermeable; edge/vertex modes use other groupings.
- `DryComponent`: connected component of the dry graph.
- `DryInterface`: contact record between a dry component and wet components,
  external links, `OCEAN`, or the hull/exterior context.

### 1.6. Motif Layer

- `Motif`: derived internal structure inside or around a
  `Component`.
- `DryMotif`: candidate motif derived from dry components and dry interfaces.
- `ReducedComponentGraph`: graph produced by component lumping.
- `ComponentMotifGraph`: semantically annotated reduced graph for paths and
  motifs.

### 1.7. Topography Layer

A topographic feature is a registered scientific finding with an identity and recoverable source evidence. DFND promotes eligible regional findings and supported boundary children. The [feature map](../../docs/content/user/feature_hierarchy_doc.md) distinguishes regional shape, boundaries and points and identifies available types.

## 2. Transformation Pipeline

The abstract pipeline is:

```text
molecular system
-> atom coordinates and radii
-> DelaunayMesh
-> R_residence and R_gate
-> residence, face, and transit states
-> transit graph and dry graph
-> Component and ResidenceRegion decomposition
-> ExternalLink clustering
-> DryComponent and DryInterface extraction
-> component and dry motif analysis
-> geometric realization
-> Topography features
```

The primary decomposition must happen before motif analysis and before feature
annotation.

## 3. Canonical Component Families

Remove `OCEAN` and its incident edges from the transit graph. Each connected
component of the remaining finite transit graph is a `Component`, interpreted
topographically together with its residence regions and external links.

Let:

```text
L(D) = number of external links from component D to OCEAN
has_residence(D) = n_resident_nodes(D) >= 1
has_open_interior(D) = any resident node in D has local class wet_open
```

A resident component with zero native wall faces takes the `percolating` override. For the other components the primary classifier uses the following cases:

```text
void(D) = L(D) == 0 and has_residence(D)
degenerate_subprobe(D) = L(D) == 0 and not has_residence(D)

surface_concavity(D) = L(D) == 1 and not has_residence(D)
pocket(D) = L(D) == 1 and has_residence(D)

nonresident_passage(D) = L(D) >= 2 and not has_residence(D)
channel(D) = L(D) >= 2 and has_residence(D)
```

`degenerate_subprobe` and `nonresident_passage` are raw/reporting
labels in v1, not promoted biological feature names. `channel` may be used as a
convenient public shorthand for a resident `channel`, but the
raw topological label should remain explicit.

`has_open_interior(D)` must be reported as a descriptor because it captures how
open the resident part is, but it must not decide the family.

The component family is determined before morphology, dynamics, function, or motif
analysis.

## 4. Raw Objects to Features

A wet component retains transit and residence support, its external links and native family. A dry component retains the dry cells, adjacency, contacts and depth observations. The catalogue may promote a finding with its source key, atoms, measurements and provenance. Internal motifs can remain attached to that parent. The [dumbbell example](../../docs/content/benchlab/synthetic/dumbbell/index.md) traces one occurrence.

## 5. Mouth status

An external link is a network observation. Where the parent family and reporting policy admit it, the bridge registers a `Mouth` child and connects it to the parent. The independent physical opening inventory remains available according to the selected query. See [boundaries](../../docs/content/dfnd/exterior_and_boundaries.md).

## 6. Gate, Bottleneck, and Throat

These terms must remain distinct.

- `gate`: face-level passability object, measured by `R_gate`.
- `bottleneck`: minimum-capacity element on a path, region, or motif.
- `throat_candidate`: low-capacity separator between an exterior-side region
  and a deeper region.
- `throat`: a validated `throat_candidate` after scoring, persistence, or
  geometric realization rules are fixed.

Only `gate` is canonical at the geometric primitive level. `bottleneck` and
`throat_candidate` are derived motif descriptors.

## 7. Chamber Status

`Chamber` is not a primary component family.

Current status:

```text
chamber_candidate = deeper, relatively high-habitability region derived after
                    component lumping or capacity analysis
```

A chamber becomes canonical only after scoring and stability rules are defined.
Until then, chamber-like objects should be reported as candidate motifs.

The first dry-network contract is defined in [`dry_network_and_convexity.md`](dry_network_and_convexity.md).

## 8. Metrics by Layer

### 8.1. Node and Edge Metrics

- `R_residence` for finite tetrahedra;
- `R_gate` for faces;
- wet/dry state;
- permeable/non-permeable/marginal face state;
- local class: `open`, `coast`, `sealed`;
- combined local class: `wet_open`, `wet_coast`, `wet_sealed`, `dry_open`,
  `dry_coast`, `dry_sealed`.

### 8.2. ExternalLink Metrics

- face ids;
- atom ids;
- area descriptors;
- minimum, maximum, and mean `R_gate`;
- marginal-contact flags;
- derived mouth descriptors when requested.

### 8.3. Component Metrics

- component family;
- node and edge counts;
- topological volume;
- atom and residue ownership;
- external-link count;
- topological depth descriptors;
- capacity profiles;
- confidence flags.

### 8.4. Motif Metrics

- supporting nodes and edges;
- supporting faces;
- capacity profile;
- path membership;
- geometric realization;
- candidate/validated status.

### 8.5. Dry Metrics

- dry component id;
- dry node and edge counts;
- dry interface ids;
- minimum, mean, and maximum `face_depth`;
- adjacent concavity component ids;
- adjacent external link ids;
- OCEAN exposure descriptors;
- local class composition;
- candidate dry motif descriptors.

### 8.6. Feature measurements and possible annotations

- component or dry-motif metrics;
- geometric metrics;
- derived mouth or rim geometry;
- morphology descriptors;
- dynamic descriptors;
- functional annotations.

## 9. Confidence Flags

DFND records should be able to carry confidence flags.

Recommended flags:

- `canonical`: follows the current canonical contract without marginal events;
- `marginal`: one or more decisive comparisons are within tolerance;
- `degenerate`: local geometry is singular or near-singular;
- `low_confidence`: result is retained but should be interpreted cautiously;
- `experimental`: descriptor depends on a non-canonical motif or lumping rule;
- `derived`: descriptor is computed from a canonical object but is not itself a
  primitive.

Flags should be additive, not mutually exclusive.

## 10. Edge Cases

### 10.1. Wet-Sealed Components

A `wet_sealed` node is resident and has no permeable finite faces. Under the v1 local DFN contract it cannot have direct external links and cannot participate in an accessible transit path.

```text
wet_sealed + zero external links -> void singleton
wet_sealed + external links -> invalid state under v1 local rules
```

If a future non-local merging operation changes this behavior, that operation must be explicit and separately validated.

### 10.2. Dry-Open Nodes

Dry-open nodes are non-resident. If they have at least two permeable contacts,
they are `transit_connector` records in the transit graph. If they have exactly
one permeable contact, they are `terminal_contact` records. They should be
retained in raw diagnostics because they can mark thin passages, contact-only
regions, or numerical edge cases.

### 10.3. Tiny Components

One-node and near-zero-volume components should not be silently discarded by core
classification. They should be emitted with size and confidence flags. Filtering
is a reporting policy, not a decomposition rule.

### 10.4. Marginal External Links

External links composed only of marginal faces should be flagged. The stable
classification may choose a deterministic side, but raw records must preserve
marginality.

### 10.5. Fragmented Molecular Systems

The first policy uses one global `OCEAN` for the whole molecular system. A
per-fragment exterior context may be introduced later if fragmented systems show
clear ambiguity.

## 11. Identity and Persistence

The authoritative component-identity rules are defined in
[`component_identity_contract.md`](component_identity_contract.md).

Stable primitive support should be based on atom-defined identities:

- tetrahedron support: sorted atom quadruplet;
- face support: sorted atom triplet;
- component `support_key`: exact sorted tetrahedron support;
- contextual `component_key`: result context, side, and `support_key`;
- external-link and motif structural keys: exact supporting face/node identities
  plus their contextual parent key.

`component_id` is not a stable structural identifier. It is a local,
human-readable rank label such as `WET-1` or `DRY-1`.

Dynamic component identity is represented by unbranched `track_id` segments and
a lineage graph. Matching should be based on overlap and persistence:

- tetrahedron overlap;
- face/external-link overlap;
- atom and residue ownership overlap;
- centroid or volume continuity as secondary evidence;
- motif support overlap for motif persistence.

## 12. Fragmentation and OCEAN Policy

`OCEAN` is global by default.

Rules:

- `OCEAN` is wet by definition;
- `OCEAN` has no `R_residence`, volume, or local permeability class;
- `OCEAN` is removed before `Component` decomposition;
- all external links connect exactly one component to `OCEAN`;
- multi-fragment systems initially share the same `OCEAN` unless a future
  policy explicitly creates fragment-specific exterior contexts.

## 13. Tolerance Attachment Points

Tolerances must be attached to the objects they affect.

- wet/dry: `R_residence` versus `probe_radius`;
- permeable/non-permeable and transit-edge creation: one canonical `R_gate`
  versus `probe_radius` decision;
- external-link clustering: marginal boundary faces and face-connectivity
  policy;
- component family: `n_external_links` and wet-open presence after marginal
  resolution;
- motif candidates: capacity, depth, and persistence scores.

No hidden tolerance should silently change a component family without appearing in
raw diagnostics.

## 14. Invariants

Every implementation must preserve these invariants:

- `OCEAN` has no volume.
- `OCEAN` is not a Delaunay tetrahedron.
- `OCEAN` is wet by definition.
- `Component` objects never include `OCEAN`.
- Every finite transit node belongs to exactly one `Component`.
- Every `ExternalLink` belongs to exactly one `Component`.
- A single connected exterior opening should be one `ExternalLink`, not one per
  boundary face.
- `Mouth` descriptors derive from `ExternalLink` objects.
- Every dry node belongs to exactly one `DryComponent` under the selected dry-connectivity policy.
- `DryInterface` records preserve adjacency between dry components and wet components, external links, `OCEAN`, or hull context.
- `DryMotif` descriptors do not change concavity-component classification.
- Transit connectors contribute to movement connectivity but not to resident volume.
- Component family is determined before motif analysis.
- Component lumping must not change the primary component family.
- Filtering tiny components is a reporting step, not a decomposition step.
- Raw records must preserve marginal and degenerate decisions.

## 15. Community Terminology

The [feature map](../../docs/content/user/feature_hierarchy_doc.md) gives readers method-independent meanings. DFND's [catalogue](feature_catalog.md) documents the residence, access, wall and morphology evidence behind its names. A biological pore or a particular transport function needs evidence beyond geometric access.

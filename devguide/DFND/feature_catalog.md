# DFND classification and promotion

The [public feature map](../../docs/content/user/feature_hierarchy_doc.md) owns the method-independent catalogue. This document specifies DFND observations, native interpretations and the evidence still required for additional promotions. The [object model](object_model.md) locates the records and the [kernel/catalogue decision](taxonomy_architecture_decision.md) explains which observations survive a change of name.

The shared-face policy classifies connected free regions and their opening incidences. The local-capacity policy classifies transit components and can refine the single-link resident family using occlusion, elongation and depth. Evaluate the zero-wall resident override first. These are native predicates, with case-specific independent physical checks in BenchLab.

Registered shared-face parents support an on-demand [center volume](feature_center_volume.md).
The measure follows each parent's local regions, including disjoint parts
of shared tetrahedra. It has no threshold in classification or promotion.
The [optional centroid](feature_centroid.md) describes the same volume.
Its location and the separate free witness carry no landmark designation.
The [whole-hull balance](center_volume_balance.md) counts all wet
components before filtering. Use physical openings to classify exterior
access even when no mouth is registered. The balance never promotes a
suppressed component.

The [wall profile](feature_wall_areas.md#composition-on-the-measured-wall)
groups atom contributions to a wet parent or its registered axial chamber.
Composition describes a measured surface. Assigning or changing a label
leaves the feature family, support and relations unchanged.
The [connected patches](feature_wall_areas.md#connected-wall-patches)
and [pose evaluations](resident_pose_evaluation.md) are measurements on
the identified support. They register no new features or relations.
For a registered axial chamber, use every oriented `part_of` plane to
clip both occupancy integrals. The [tube control](resident_pose_evaluation.md#what-the-tube-measures)
distinguishes splitting a carrier across the cut from sharing it
between wet components.

[Pose reach](pose_reach_mixed.md#public-reach-query) takes one or more
strict wet parents. Every point of free occupied space has one set of
covering parents, possibly empty. Changes to that selection can change
exclusive and shared contributions. Two parents can reach the same space
without a flow edge or a common child. Reach creates no registry entry.

The [probe access profile](probe_access_profile.md) follows a fixed
center through multiple queries. A point inside a pocket or channel
can become enclosed in a void or cease to fit. Report the observed
parent at each radius. A point observation alone cannot distinguish
a groove from a pocket or assign confinement to the entire component.

The [finite passage query](boundary_passage.md) tests whether two
selected hull portions share a wet component. `Channel` and
`Percolating` parents can both support a crossing. A common opening
can span both ends, even without registered `Mouth` children. Keep
the endpoints and any independent local confinement evidence with the
evaluation. Preserve the registered family. A [point-to-point route](point_passage.md)
and its alternative after blocking crossings are evaluations on that
family. A successful bypass creates no new feature or mouth.

The [local shape extent reader](../../docs/content/user/reading_topography.md#how-much-of-a-pocket-has-each-local-shape)
reports verified partition pieces for two supplied shape observations.
Competition and the unassigned remainder stay visible on the parent.
Treat the readback as localized geometry. Whole-feature or subordinate
registration also needs the geometric and opening evidence in the
[wet morphology decision](wet_morphology_hierarchy.md).

The [section exit query](../../docs/content/user/reading_topography.md#can-the-probe-leave-sideways)
records sampled straight exits on an existing wet feature. The
physical opening and the role relative to a chosen terminal pair
are distinct. A `Percolating` feature can report both sides within
one physical opening, with every public mouth field left empty.

The [connected section evaluation](connected_section_access_results.md)
follows the selected piece of one parent in a transverse plane or
finite slab. It attaches a physical path-existence result to the
given station and window, with original opening witnesses and virtual
cap access.

With [the slab boundary option](slab_boundary_results.md), a reader can
inspect each source atom's curved area and the original dry banks of
the clipped structural shores. This evaluation applies to the same
bounded piece. A bank can share atom IDs with one or more other banks,
and curved wall can be present in a piece with zero shores.

The [bounded route profile](route_access_profile_results.md) attaches
the preceding measurements to a supplied route, one slab per requested
interval. The reported access and surface areas depend on that interval's
scale. Endpoint opening IDs identify the route and can differ from the
original openings reachable inside a particular slab.

The [limiting atoms on a traversal](route_chemistry.md) are obtained
with `get_feature_route_profile`. They describe expansion at each point
of the supplied path. The set can be disjoint from the lining atoms
on the wall returned by `get_feature_route_access` for the same interval.
Neither query creates new registered features.

## Concavity (the negative space: wet resident components)

For components outside the zero-wall override, count native external
links. With residence and one link, `shared_faces` reports `pocket`.
This identifies the access family. Under `local_capacity` the two
one-mouth rows below refine that family when the occlusion ratio is
available. With no ratio the topological family stands.

A whole-region `groove` or `cleft` takes the regional ID without an
extra enclosing `pocket`. Local measurements on a stretch of a strict
parent do not create child IDs. The [hierarchy study](wet_morphology_hierarchy.md)
tests when one shape describes the whole, when a part deserves its
own support and when no single interpretation dominates. It leaves
the predicates below unchanged.

| Component signature | Generic | Refined leaves (refining metric) | Status |
| --- | --- | --- | --- |
| `0 mouths, resident` | **`void`** *(a.k.a. `enclosed_cavity`)* | sealed-water / gas-pocket / packing-defect *(chemistry, dynamics)* | ✅ generic / ⏳ leaves |
| `1 mouth, resident, occlusion > 1` | **`pocket`** *(occluded)* | buried / surface / cryptic *(buriedness, dynamics)* | ✅ generic / ⏳ leaves |
| `1 mouth, resident, occlusion ≤ 1` | **`open_concavity`** *(open)* | **`cleft`** (deep, by buriedness) 🔶 / **`groove`** (elongated, by elongation) 🔶 / `dish` ⏳ (descriptors) | ✅ generic / 🔶 `cleft` (depth) + `groove` (elongation) provisional thresholds (S12); `funnel` is a *motif* (access), not a leaf |
| `≥2 mouths, resident` | **`channel`** | tunnel / pore / branched (centerline branching) | ✅ generic / ⏳ leaves |

Counting alternative paths does not count mouths or channels. Keep
[route evaluations](../topography_conceptual_contract.md) attached to
their owner. A single channel can carry several objectives and a void
can support a circuit. These measurements alone add no catalogue leaf.

The local nonresident diagnostic families are `degenerate_subprobe`, `surface_concavity` and `nonresident_passage` for zero, one and multiple links respectively. Their presence in the raw classification does not imply a public void, pocket or channel.

## Solid side: convexity + buried cores (the dry components) ⏳

The [strict contract](strict_contact_contract.md) adds geometric bank
adjacency and two depth sources. A shore belongs to the structural
description. Its incident wet region IDs are candidates for a reach test.
These observations leave the feature and motif promotion rules unchanged.

Component correspondence: the **dry side** (dry banks). It carries two generics: a
surface **convexity** (relief bulging out) and an internal **buried core** (solid,
*not* convex, not a cavity). Neither is promoted to a feature yet.

| Component | Generic | Refined leaves | Status |
| --- | --- | --- | --- |
| dry bank, surface relief | **`generic_convexity`** | protrusion / dome / spine / knob / bulge / ridge_cap / buttress / pinnacle | ⏳ future (no promotion yet) |
| declared raised group over a verified retained center hull | **`protrusion`** | connected relief volume on dry carriers with optional subset assessments | Explicit [registration](relief_and_interface_admission.md#dry-relief-evidence) on a strict capture |
| directional raised candidate | candidate for **`protrusion`** | upward hull incidence, verified rim and candidate assessment | Opt-in [discovery](relief_and_interface_admission.md#directional-candidate-discovery) before registration |
| dry bank, fully internal | **`buried_core`** | (packing core / hydrophobic core) | ⏳ future |

## Mixed (two-body lining) 🔶

A wet component lined by multiple dry banks can acquire an interface descriptor. Dry banks and septa carry geometric evidence. A localized molecular interface requires identified participants and a supported patch.

| Component | Generic | Refined leaves | Status |
| --- | --- | --- | --- |
| wet, `n_dry_contacts ≥ 2` | **`interface`** *(generic_mixed)* | patch / joint / saddle / trench | 🔶 detected (n_dry_contacts) / ⏳ promotion |
| declared participants with a qualified positive projected area | **`interface`** | convex envelopes or explicit footprint unions with local dry sections and optional planar topology and boundaries | Explicit [registration](relief_and_interface_admission.md) on a strict capture, with a typed realization |

## Boundary (1D, children of a feature)

For the [boundary roles](wet_feature_delivery.md#recover-the-coast-shore-beach-and-past-beach),
distinguish carrier classes, wet–dry polygons, probe-body reach and
limiting atom contacts. These observations can describe a parent
without creating a boundary child.
The [strict contact readers](strict_contact_contract.md#read-contacts-from-either-side-of-the-adapter)
recover which passages belong to each parent even on a shared carrier.
The [free opening areas](feature_opening_areas.md) use those same
patch IDs. Each physical opening carries an optional mouth ID.
Measuring an opening does not register a new child.
The [wall reader](feature_wall_areas.md) associates each positive-area
patch with its original atom and incident wet region. A contributing
atom can lie outside the carrier. Keep these measurements separate
from carrier membership and point or curve contacts.
The [atom contact reader](feature_atom_contacts.md) recovers all three
roles for one parent or [registered axial chamber](registered_axial_chambers.md#atom-roles-on-both-sides-of-the-throat).
It keeps one representative tangency for each incident region and atom.
The chamber record returns its existing containment relation. Reading
the wall adds no feature or relation.
The [local beach reader](local_beach_existence.md) records probe-body
reach by incident region and shore. A positive witness gives the parent
a placement. It creates neither a mouth nor a new child.
The [component reader](feature_shore_reach.md) keeps those rows and
tests other tetrahedra of the same parent. A shared patch belongs to
the covered surface once, even with two distinct source regions.
The [area reader](feature_shore_areas.md) measures one such polygon
with separate bounds on the union and the shared part.
The [whole-feature reader](feature_shore_coverage.md) measures the
combined area of incident shores and the area missed by a local
calculation. These remain descriptors of the selected parent.
The [dry cell reader](feature_dry_sweep.md) measures the body sweep
inside one selected dry tetrahedron, including targets without a shore.
This descriptor leaves the parent and its children unchanged.
The [past-beach reader](feature_past_beach_volume.md) counts the
portion inside the dry mesh once per parent. Its per-cell reach
decisions do not change the center network or create children.
The [full sweep](swept_volume.md) compares one or more registered
parents on all wet and dry targets. Shared volume is a measurement
relative to the selection. It creates no edge or parent relation.

Component correspondence: a **face cluster** on a component's boundary.

| Component element | Generic | Refined leaves | Status |
| --- | --- | --- | --- |
| admitted external link on a reported pocket/channel family | **`mouth`** | independent source key and face/patch support | Registered boundary child |
| non-permeable wet↔wet constriction | **`neck`** *(constriction / closed throat)* | — | 🔶 measured (n_septa) / ⏳ feature |
| coast / exterior wall cluster | **`generic_boundary`** | base_rim / lip / furrow / seam / isthmus / edge_loop / branch_line / hinge_line / ridge | ⏳ |

`ridge` is a 1D crest line (a convex boundary *between* concavities) -- it lives
here (boundary), not in the convexity surface patches; `spine`/`ridge_cap` (2D
relief) stay under convexity.

## Point (0D) ⏳

Component correspondence: a distinguished **node/atom** of a component.

| Component element | Generic | Refined leaves | Status |
| --- | --- | --- | --- |
| distinguished location on a feature | **`generic_point`** *(Feature0D)* | depth-point / pit / apex / summit / saddle_point / ridge_tip | Proposed landmarks. A local-capacity depth region can cover several nodes. |
| localized meeting of corridors | possible junction landmark | bifurcation | Available as a motif on qualified Channel supports. The representative point, incident arms and spatial extent have separate evidence. [Public channel motifs](public_channel_motifs.md) |

## Neutral

A resident component with `n_wall_faces == 0` receives the native `Percolating` label and the public shape `neutral`. A zero count is a statement about carrier faces. At 0.4 Å the [paired lattices](../../docs/content/dfnd/classification.md) retain 49 matched physical openings each. The regular lattice registers no mouth children under the current rule.

The [strict depth query](../../docs/content/benchlab/synthetic/public_projection_audit.md#depth-and-opening-ownership-across-features)
returns all physical openings through the registered parent, with a
nullable public mouth ID. Count crossings to the nearest hull-incident
region, with zero on that region and undefined depth for enclosure.
This descriptor leaves the neutral override and the catalogue unchanged.

Apply the [passage and confinement decision](taxonomy_architecture_decision.md#passage-and-confinement)
across families. A `Channel` can span specified sides. A `Percolating`
can include a laterally enclosed stretch. Neither observation changes
the shape type or the opening promotion rule. The [full lattice](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md)
keeps the same name while the crossing geometry changes.

## Motifs within a component

Motifs describe internal or boundary substructure on identified support. An admitted `Mouth` has an independent public ID. The chamber and throat records in the dumbbell remain provisional entries on the parent. The [DFN resource inventory](component_motifs.md) identifies what each query computes and which synthetic controls can test a proposed refinement.

| Motif | What | Status |
| --- | --- | --- |
| `external_mouth` → `Mouth` | localized opening support on an eligible parent | ✅ |
| `chamber` | candidate subregion (merge-tree basin) | 🔶 provisional |
| `throat` / `bottleneck` | an internal constriction in the local-capacity merge tree. The native `bottleneck` selects the most prominent throat. A physical limiting radius between specified endpoints needs a complete route analysis. | 🔶 provisional |
| `junction`, `connector` | connected physical pieces with checked exterior or interior arms | Available from a [Channel motif query](public_channel_motifs.md). Roles are local to the inferred support. |
| `blind_arm`, `returning_arm` | one lateral piece with one or two verified attachments to a through corridor | Available from the same query on the qualified straight-axis controls. |
| Depth core and depth saddle | a connected local maximum of nearest-opening hop depth, and a pass joining previously disjoint deeper groups | Available on a strict parent from [`get_feature_depth_motifs`](../../docs/content/user/reading_topography.md#find-depth-cores-and-saddles). Extent and identity refer to the captured mesh, and a surface saddle requires wall evidence. |
| Sampled capacity core and interior join | a lobe first observed in a radius sweep, with bounded capacity and its first communication with another lobe inside the hull | Available on a strict parent from [`get_feature_capacity_motifs`](../../docs/content/user/reading_topography.md#follow-capacity-cores-as-the-probe-radius-changes). Events and routes refer to sampled probe radii. |
| Surface pass | the wall-height event joining two basins on a designated continuous wall | Available as a parent motif on a [qualified coplanar chart](../../docs/content/user/reading_topography.md#does-the-saddle-lie-on-a-continuous-wall) or a [resolved inferred separator](public_wall_separator_inference.md) with matching gap and wall ownership evidence. A finite interior join has its own evidence. |
| Layer passage | connectivity of selected basin points in a finite section or capped volume | Available as an [evaluation on the parent](public_layer_passage.md). Supply transverse planes to read the free gaps and their basin incidence at each sampled level. |
| Separator wall event | localized contact, opening or closure on a specified transverse wall plane | Available as an [evaluation on the parent](public_wall_events.md), with limiting atoms and adjacent samples. A surface-pass motif requires evidence that ties the event to what the selected basins can reach. |
| Axial capacity core and throat | chamber peak and the limiting interior passage between adjacent cores | Available on a [certified matched-ring support](public_axial_capacity.md) with peak and throat enclosures, core support and exact pass/fail DFN observations. |
| Axial chamber motif → `Chamber` | the connected extent on one side of a certified interior throat, associated with a capacity core and an original opening | The [qualified two-chamber parent](axial_chamber_motifs.md) exposes both motifs. [Explicit registration](registered_axial_chambers.md) gives each a feature ID and a `part_of` relation. |
| Rooms in an axial chain → `Chamber` | the connected parts between successive certified throats, including the two terminal parts | [Joint measurement on the parent](public_axial_capacity.md#ordered-rooms-at-the-captured-probe) reports volume per wet region and signed incidences. Part IDs are local to this partition. [Register the complete chain](registered_axial_chambers.md#registering-the-complete-chain) for child IDs. Interior rooms have two portals, zero exterior openings and one containment each. |
| Chamber window | The boundary where a chamber meets a particular arm. A throat may coincide with it. In the [staggered case](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_measures.md) the narrower section can lie beyond it. | A supplied window can be part of a [joint partition](joint_physical_partition.md). The [parent chamber query](../../docs/content/user/reading_topography.md#how-much-of-a-chamber-is-shared-by-several-cuts) checks sets of supplied windows and preserves common, possible and disputed extent. Automatic window-motif or child registration has separate criteria. |
| `funnel` | the **access** zone that *directs* solvent inward: a steady, appreciable narrowing of the clearance with depth (a directing truncated cone, distinct from a tube). `morphometrics['funnel']` = {gradient, steadiness, is_funnel}. NOT a leaf of `open_concavity` -- the tapering of a closed cavity is the `occlusion` descriptor, not a name | 🔶 provisional (gradient/steadiness thresholds, S12) |
| `depth_region` | a connected part of one layer of equal hop distance from an exterior contact | Available in `local_capacity`. An enclosed component uses zero as its depth convention. |

**Chamber roles** (refinements of a `chamber` motif by its position in the
hierarchy -- the relocated `vestibule`/`ampulla`/`alcove` vocabulary): `vestibule`
= a shallow antechamber near the mouth before a deeper constriction; `ampulla` =
a dilated bulb chamber behind a neck; `alcove` = a side recess off the main path.
⏳ future (ride the chamber hierarchy + depth; see component_motifs.md / Q25).

## How to extend (the recipe)

To add a refined leaf: (1) add the **quantitative metric** that distinguishes it
(e.g. elongation/axis for `groove`); (2) register the leaf name in
`output_status` (status `provisional` until validated); (3) refine in the catalog
`classify` from the generic. To add a new shape-type's generic: do it **when DFND
promotes components in that shape-type** (concavity now; convexity/mixed when their
promotion is built), not speculatively.

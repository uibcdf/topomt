# Topography conceptual contract

Accepted public semantic direction under [Forgejo #56](https://git.uibcdf.org/MolI/topomt/issues/56). Consult the [implementation gates](topography_implementation_route.md) for adoption of general supports, participants, relations and evaluations.

The [public feature map](../docs/content/user/feature_hierarchy_doc.md) is the reader's catalogue. It shows two views: scientific kinds and their available methods, and relations between individual findings. Keep both views aligned with [the registry](../topomt/features/__init__.py), [the native promotion bridge](../topomt/dfnd/api.py) and provider-specific evidence. The [executed channel](../docs/content/user/reading_topography.md) and [saved CASTp and filtered shell](../docs/content/user/interpreting_results.md) exercise the contract without requiring a reader to inspect a graph.

## 1. Governing decision

**DFND is the native semantic reference; Topography is the public scientific
model.** DFND grounds the distinctions between geometry, identity, observables,
classification, accessibility, boundaries, and internal regions. A public user
can work with these concepts without knowing a Delaunay graph, wet/dry node,
component, motif, or OCEAN.

The implementation-specific substrate remains under `topography.dfnd`.
Third-party methods adapt their own results to the public model with explicit
evidence and capabilities. They need not implement DFND's substrate. A local
reimplementation of a third-party method retains that method's identity and
definition; it does not become DFND by running inside TopoMT.

The governing DFND references are the [object model](DFND/object_model.md),
[kernel/catalog decision](DFND/taxonomy_architecture_decision.md),
[feature catalog](DFND/feature_catalog.md),
[identity contract](DFND/component_identity_contract.md),
[mesh/query contract](DFND/checkpoint_query_contract_2026_06_14.md),
[interface analysis](DFND/interfaces.md), and
[metrics contract](DFND/metrics_contract.md).

## Reading and maintaining the catalogue

The regional shape families are concavity, convexity, mixed and neutral (catalogue dimension 2). Boundaries/lines have dimension 1 and landmarks dimension 0. A free-center volume, a surface patch, an axis, a source-atom set and a point each give a different spatial support. Every measurement must name the one it uses. Register a child only with localized evidence, identity and a supported relation. Current parent/child registration admits 0D/1D children of 2D parents. A chemical property can characterize an existing feature, independently of its class. See [feature-specific physicochemistry](pending_proposals/topographic_physicochemistry.md).

A catalogue update should identify the producing route, the evidence for its name and location, and what a reader can inspect. Keep a proposed name, a registered class, a provisional numerical rule, an observed public return and an independent geometric reference distinguishable. The [implementation gates](topography_implementation_route.md) cover broader neutral support, participants, typed relations and evaluations.

A strict DFND parent can be queried for [nearest-opening depth](../docs/content/user/reading_topography.md#how-deep-is-a-pocket-and-what-if-there-is-no-exit)
using its public ID. The profile links each physical opening to its
registered mouth when one exists. A missing mouth ID alone never
establishes enclosure. A depth field on a fixed mesh is an evaluation.
Tied deepest regions carry witnesses and retain their individual
support. Their depth does not promote a landmark or a new feature.

The [depth motif query](../docs/content/user/reading_topography.md#find-depth-cores-and-saddles)
uses the same registered support. It reports connected depth maxima,
their first join levels, and the saddle plateaus and crossings linking
deeper groups. At a chosen cutoff a group can contain several core IDs.
These are graph motifs on a particular mesh and captured probe radius.
Surface interpretation needs its own wall support.

For a [measured wall](DFND/feature_wall_areas.md#composition-on-the-measured-wall),
an atom label is an observation on the positive-area part presented to
that particular feature. Count lining atoms once and sum each atom's
contributions across its regions. Retain missing labels, coverage and
the assignment source. A group of labeled atoms alone cannot establish
a connected surface patch or a new topographic feature.

On a [supplied traversal](DFND/route_chemistry.md), measure the length
over which an atom limits local expansion of a centered sphere. Share
ties equally and retain isolated contributors at zero length. Keep the
parent, path objective, direction and repeated visits. Atom identity
and chemical assignments can be shared with a wall measurement.
Length, positive-area wall support and contact area have different
denominators. The profile is an evaluation of the existing parent.

The [capacity motif query](../docs/content/user/reading_topography.md#follow-capacity-cores-as-the-probe-radius-changes)
scopes a strict probe-radius sweep to one captured wet parent. It
retains the sampled lobes, their shape supports and bounds on the
radii of first appearance and first interior join. Lobe identities
belong to the sweep. Opening lineage, gained exterior access and the
evidence of finite interior passage are recorded separately.

The [axial capacity query](DFND/public_axial_capacity.md) qualifies
the same core and throat roles on a matched-ring support. It certifies
physical locations and capacity bounds, locates the core supports at a
stated probe and retains the original meshes' passing and failing
regions. A different triangulation can give different native crossings
for the same physical throat.

The [measured axial chambers](DFND/axial_chamber_motifs.md)
are local motifs on that same parent. Their identities combine
the capture, the certified cut and their connected side support.
Each carries its own region-volume intersections and incidence
to the parent channel's registered mouth. Shared original wet
regions can contribute to both motifs. Their common interior
portal has geometric area and incidence to both chambers.

The [serial measurement](DFND/public_axial_capacity.md#ordered-rooms-at-the-captured-probe)
orders connected rooms along a certified opening chord. Each room
identifies its capacity core and the side it occupies at every incident
portal. A terminal room has one physical opening and one portal. An
interior room has no physical opening and two portals. Several rooms
can therefore have identical exterior incidence. Identify a part within
its captured partition. The measurement creates no `Chamber` IDs or
`part_of` relations. The separate two-child registration rule still
requires one original Mouth on each side.

The [surface pass query](../docs/content/user/reading_topography.md#does-the-saddle-lie-on-a-continuous-wall)
reports wall-height motifs on the declared coplanar support of a wet
parent. It preserves the wall frame, tied joining passes, positive-area
supports and corresponding free probe-center witnesses. A separate
finite route retains the depth join through the volume. A certified
wall-layer separation applies to the two identified banks and the
stated dilation.

The [layer passage query](DFND/public_layer_passage.md) evaluates
chosen probe-center anchors in parallel sections and optional capped
volumes. Named transverse planes keep every free chord piece and its
incidence to the supplied anchors. A gap and a route through it have
separate evidence. This is an evaluation on the owning feature. An
inferred surface motif still requires localization of the wall event.

The [wall-event query](DFND/public_wall_events.md) locates critical
contacts on the supplied separators of a registered feature.
Position and height bounds retain source atoms and simultaneous contacts.
The adjacent sectional samples carry basin and gap incidence.
The query supplies evidence for a wall motif, with the separator,
window and parent identity needed to read it.

The [wall inference query](DFND/public_wall_separator_inference.md)
proposes separators from the parent's positive-area wall atoms.
On a resolved wall, match the exact limiting atoms of a gap opening
to the atoms bounding the newly connected gap in the adjacent sample.
A wall-pass motif records the height, position, source atoms and
incident wet regions with positive wall area. Alternative planes
remain inspectable evaluations when their selection is ambiguous.

The [boundary passage query](DFND/boundary_passage.md) evaluates two
parts of the hull in one strict result. A connection through the
exterior cannot establish passage. Keep the finite owners on both
sides, including those suppressed by reporting. Two distinct owners
can both connect the same two faces. Preserve every such parent.
The query does not add relations to the registry.

The [section exit query](../docs/content/user/reading_topography.md#can-the-probe-leave-sideways)
retains every sampled ray and the exact first hull point. A free
segment identifies the original owning patches, including crossings
that touch more than one patch. Terminal sets refer to these patches
and can lie within one physical opening. The sampled result describes
one station at a given normal. The evidence for continuous lateral
enclosure across an interval needs its own support.

The [connected section query](../docs/content/user/reading_topography.md#can-the-probe-reach-an-opening-by-turning)
restricts motion to a plane or the slab between two supplied cap
positions. Its selected piece is scoped to the station and original
parent. Return virtual cap contacts and witnesses to original hull
openings separately. A conclusion about access within a slab stays
at that scale. The same parent can occupy multiple pieces there.

The [slab boundary evaluation](DFND/slab_boundary_results.md) reports the
selected piece's curved wall by original atom and the clipped structural
shores by original dry bank. A shore requires a witness of the selected
piece in the incident wet tetrahedron. Membership of a wall atom in a
bank leaves its curved area attached to its original atom. Reaching a
shore with the entire probe body requires the separate sweep evidence.

The [route access query](DFND/route_access_profile_results.md) associates
those observations with selected intervals of a verified polyline. Its
result keeps the full route's endpoint opening IDs distinct from the
opening witnesses and virtual caps of each slab. Merge interval overlaps
when measuring length for an outcome. At overlapping scales, two
different outcomes can cover the same stretch. Each measurement keeps
its spatial support and the unmeasured intervals remain explicit.

The [point passage query](DFND/point_passage.md) follows the same
finite space between specified probe centers. It can test which
openings and routes remain accessible after blocking crossings.
Keep endpoint ownership and opening identity tied to the original
map even when the trial separates the points. Enclosed positions
can communicate without reaching any mouth.

The [probe access profile](DFND/probe_access_profile.md) is an evaluation
at a fixed position in a captured frame. Each sample can belong to a
different topographic feature. A shared position establishes a spatial
correspondence across radii. Feature IDs, openings and local region IDs
belong to their respective results. An enclosure interval applies only
to that position and cannot change a public name.

For [face contacts](../docs/content/user/reading_topography.md#can-two-pockets-share-a-face),
the registered parent selects local passages. The geometry of a
shared polygon and its blocked remainder stay on the mesh. A
neighboring cell gives structural context. Its atoms acquire no
additional molecular role through this operation.

The [local beach decision](DFND/local_beach_existence.md) belongs to
one parent, wet–dry polygon and incident region. Preserve multiple
entries on the same polygon. A positive placement demonstrates body
reach while the center stays in the wet carrier. A local exclusion
leaves other carriers open. The [component decision](DFND/feature_shore_reach.md)
checks the other carriers of the same finite parent and keeps the
source of each reported placement. A shared patch needs its own
witness. Both evaluations leave the feature registry, relations,
atomic roles and center connectivity unchanged.
An explicit [wet-wall registration](DFND/relief_and_interface_admission.md#local-wet-wall-contact)
records a `reaches_shore` relation from a captured wet feature. The selected
incident region certifies a disk on the common wet–dry polygon. The relation
retains the dry bank and the original carrier atoms, separate from atomic
wall and limiting-contact measurements. It adds no feature ID.
The [coverage intervals](DFND/feature_shore_areas.md) refer to one
polygon on that parent's mesh. The union counts shared patches once.
The [whole-feature measurement](DFND/feature_shore_coverage.md) combines
distinct incident polygons. A shared carrier can expose the same polygon
to another parent, so a sum over parents may count area twice.
Keep this planar area separate from the curved wall and atomic surfaces.
The [swept volume](DFND/feature_dry_sweep.md) belongs to a parent and
a dry target on that mesh. Count the union once even if several shores
touch the cell. The body can also reach a cell with no incident shore.
The cell remains dry for center connectivity.
The [past-beach volume](DFND/feature_past_beach_volume.md) aggregates
the dry portion for one feature. Retain its mesh and probe context.
Sweeps from different parents can overlap even where the centers
cannot communicate. Use the [full sweep](DFND/swept_volume.md)
to measure that overlap and the exclusive contribution of each
selected parent on the same hull. Keep the registered parents distinct.

The [opening-area measurement](DFND/feature_opening_areas.md) follows
the physical openings of a strict parent. It sums only that parent's
free hull patches. The result includes openings without a registered
mouth. The evaluation leaves `Mouth.area` and the parent relations intact.

The [wall measurement](DFND/feature_wall_areas.md) separates the
probe-center wall from the corresponding area on the original atoms.
Both belong to the selected wet support at one probe radius. Use the source indices
in its `atoms` table for sites with a surface patch. Preserve the
original carrier `atom_indices`. The [atom contact measurement](DFND/feature_atom_contacts.md)
adds points and curves with zero area. Read `support_atom_indices`
for carrier vertices, `wall_atom_indices` for positive-area patches
and `contactable_atom_indices` for all possible limiting contacts.
These on-demand selections leave the original feature, its candidate
lists and the default calculation unchanged. For a [registered axial chamber](DFND/registered_axial_chambers.md#atom-roles-on-both-sides-of-the-throat),
its `part_of` relation identifies the oriented cut. Count each carrier
with free volume on that side. Use *atoms lining this chamber* for
positive-area wall atoms on that support. Define the term separately
when reading a different method.

A [center volume](DFND/feature_center_volume.md) belongs to the
registered wet parent at its probe radius. Sum disjoint local regions
by their DFN membership. Keep the numerical bounds and source carrier
for each contribution. This quantity includes sealed space within a
void and carries no inference about ligand occupancy or binding.
The [volume centroid](DFND/feature_centroid.md) can lie in an obstacle
or a different component. Report its numerical precision and component
membership separately. Retain an explicit free witness from the requested
parent. Neither position establishes a binding site or a point feature.

The [center-volume balance](DFND/center_volume_balance.md) covers the
whole captured hull at one probe. It retains native contributions even
if the reporting cutoff hides a parent. A row links to a registered
feature when available. Physical openings determine access independently
of the number of registered children. An empty list of exported features
alone cannot reproduce this measurement.

**Passage and confinement (2026-12-16).** A topographic feature can
support passage between specified sides and local confinement on the
same route. Retain the identities of the finding, boundary supports
and probe. A crossing belongs to an endpoint pair, a confinement
profile to a route and its measured intervals. Neither creates a child
or forces a change of family. The [hierarchy decision](DFND/taxonomy_architecture_decision.md#passage-and-confinement)
preserves `Percolating` as the native compatibility class. The
[reader example](../docs/content/user/reading_topography.md#can-the-probe-cross-a-lattice)
uses the available opening records. General passage and confinement
profiles remain BenchLab studies.

A channel can carry a [measurement for each of its mouths](../docs/content/user/reading_topography.md#which-exit-can-a-walker-reach-from-here).
Its strict DFND profile maps query-local interior regions to registered
mouth IDs, with an interior-hop distance and an equal-crossing first-exit
probability at the stated probe radius. These evaluations require complete
mouth relations and can describe an ordinary or branched channel regardless
of whether a junction motif has been localized.

**Route identity (design decision, 2026-12-14).** One `Channel` can
support multiple routes, even between the same pair of mouths. Attach
each route as an evaluation of the feature for a stated probe, support,
endpoint policy and objective. A short feasible route, a widest passage
and a probable transit under a specified stochastic model are different
questions. Preserve competing answers, uncertainty and validation scope.
A closed circuit inside a `Void` needs no mouth or fictitious endpoint.
Finding or losing such a circuit alone creates no new feature or relation.
The [spatial plan](DFND/spatial_characterization_itinerary.md#4-follow-a-corridor)
tracks this design. BenchLab curves are not a public route collection.

## 2. Scientific entities and responsibilities

The following names identify concepts, not committed Python class names.

| Entity | Responsibility | Boundary |
| --- | --- | --- |
| Analysis context | Identifies input coordinate/topology snapshots, selections, atom maps, method/backend/version, parameters, and policies. | A live molecular-system reference alone is insufficient provenance. |
| Feature | A public topographical finding with identity, support references, classification evidence, and provenance. | Molecular selections and raw engine records are not automatically features. |
| Spatial support | Declares the geometry a finding or evaluation refers to and how it can be recovered. | A lining-atom set is not a complete spatial region. |
| Molecular participant | A named, contextual reference to selected atoms supplied by MolSysMT. | It is neither a new molecular topology nor a DFND dry bank. |
| Scientific relation | A typed connection with validated endpoints, context, definition, and supporting evidence. | An A–B edge alone does not realize an interface spatially. |
| Evaluation | A defined observation or calculation over specified features/supports/participants in a characterization context. | Its value is not an intrinsic property of every occurrence of the feature. |
| Classification | A catalog interpretation justified by observations and a versioned policy, including maturity and relevant margins. | The human name and Python subclass do not establish geometric identity. |
| Provenance | Recoverable source records and derivations, including promotion and independently calculated quantities. | Raw records are evidence, not a second editable canonical model. |

Topography owns a coherent semantic result and its feature registry. Future
participant, relation, and evaluation registries compose with it. The existing
Mapping behavior and feature access remain compatibility requirements.
Trajectories, probe sweeps, and comparisons collect contextual results; they
carry cross-result correspondences rather than making one result mutable along
those axes.

## 3. Spatial support and representation

A support declaration identifies its kind, coordinate/input context, available
primitives, recovery path, and completeness. Possible realizations include
sites, point sets, surfaces, boundary loops, and volumetric regions. Multiple
representations may derive from the same canonical support. A rendered mesh is
not automatically canonical analysis geometry.

DFND support can reference exact atom-defined tetrahedra, face clusters, or
validated subregions. Provider support can reference that provider's sites,
triangulation, region decomposition, or original record. An atom-only export
declares spatial reconstruction unavailable; it must not receive a fabricated
exact-region identity or geometry-dependent capability.

Exact identification of tetrahedral support does not imply an exact physical
volume. A volume definition also specifies resident/connectors, atomic exclusion,
radii/probe convention, and numerical accuracy. Recovery and measurement
capabilities remain distinct.

The [feature extent reference](../docs/content/user/feature_extent.md)
evaluates a measured selection on shared disjoint primitives, including
partial overlap of an individual primitive. The result identifies the
selection, source support, reference, unit and error bounds. It can compare
a registered feature or a proposed motif wherever those measures exist.

Keep these roles separate:

- **Structural support:** the primitives that define the region or boundary.
- **Support atoms:** the source atoms defining these primitives. For a
  DFND regional parent, `atom_indices` records carrier vertices. Preserve
  the declared role on other methods and boundaries.
- **Lining atoms:** atoms delimiting the space available to the probe
  center. State the method's wall criterion and the dimension of the
  contribution when known.
- **Contactable atoms:** possible contact on the original atoms from the
  stated component, including a limiting tangency under strict clearance.
- **Contacted atoms/sites:** the subset selected by a particular contact rule.

DFND's `accessible_atom_indices` is the compatibility union of carrier
atoms and any additional dry-coast candidates. Physical reach, limiting
contact and positive wall area each require evidence from the specified
component. A ligand pose has its own contact evaluation. Preserve the
[three questions per atom](DFND/wet_feature_delivery.md#three-questions-per-atom)
when reading the [native fields](../topomt/dfnd/components.py).
Evaluations must declare which support and atom role they use.
Do not call a loose neighborhood query geometric feature membership.

The legacy `dimensionality` indexes (0D/1D/2D) remain separate from the geometric
dimension of a particular realization. A Pocket may have a 3D region and a 2D
boundary; a Mouth may have an aperture patch and a rim. No dimension/class
migration is authorized solely by this distinction.

## 4. Identity, classification, and promotion

Distinguish four identities:

1. **Registry identity:** the human-addressable `feature_id` within Topography.
2. **Source occurrence:** the exact native result or provider run and source
   object that produced the finding.
3. **Structural support:** exact recoverable primitives on a compatible
   atom/coordinate substrate, when available.
4. **Correspondence:** evidence relating occurrences across queries, frames,
   poses, systems, or providers. It is not inferred from equal display IDs.

For the local-capacity DFND graph, `support_key` hashes the sorted atom-defined tetrahedra. With shared faces a split cell needs distinct region support. `carrier_support_key` still identifies the carriers. The full support remains recoverable. `component_key` combines result context,
side, and support. It excludes a catalog family/name. Changing a probe changes
contextual identity even when support stays equal. Reclassification by a catalog
policy does not itself change the source geometric support.

For a provider lacking exact region support, identify its source occurrence
honestly. Neither equal atom sets nor equal pocket numbers prove equivalence to
a DFND region. Cross-system atom correspondence requires an explicit mapping;
the current same-order atom-index substrate is not universal atom identity.

Classification records preserve the reported provider label separately from
TopoMT's inferred or canonical interpretation. A native canonical catalog
assignment requires its defining observations. If an adapter cannot establish
them, it retains the reported label and declares that limitation. Existing
Pocket-like imports need an explicit compatibility view during adoption, rather
than silently acquiring DFND pocket predicates.

Native confidence/marginality is per relevant output and threshold; it is not a
universal probability that the site is biologically functional. Preserve
canonical, provisional, experimental, and diagnostic maturity where applicable.

Promotion is a recorded derivation, potentially many-to-many: a component and
its validated substructures can yield a feature subgraph; an interface can
assemble several supports. Motifs remain native objects until promotion defines
public support and invariants. Passing raw motif dictionaries through dynamic
attributes is not that promotion contract. Add feature classes only when their
invariants or behavior justify them; adjectives do not require subclasses.

The [wet morphology decision](DFND/wet_morphology_hierarchy.md) separates
the type of a finding from its role in a particular result. A `Groove`
or `Cleft` can describe the whole region. A localized groove along
the approach to a pocket may instead be a part of that larger finding.
In the latter case preserve the distinction between the whole support
and the interior beyond a constriction. A `part_of` relation requires
evidence of containment in the selected parent. Access alone cannot
establish it. Preserve peer findings or unresolved alternatives where
the evidence cannot select a principal finding. General recognition
of these roles remains under study.

The [local shape extent reader](../docs/content/user/reading_topography.md#how-much-of-a-pocket-has-each-local-shape)
associates declared cleft and groove observations with the current
wet parent's measured partition and its spatial-support identity.
Competing and unassigned pieces retain their own bounds. Part IDs are
local to that partition. The opening IDs and support atoms refer back
to the captured query. Support atoms identify contributing carriers.
Physical wall area and contactability have separate evaluations.
Whole-feature admission additionally requires one supported shape over
the full connected extent, compatible opening and access evidence, and
resolution of any scientifically relevant competing interpretation.
When those requirements are open, read the observations on the parent.

For example, a **chamber window** in BenchLab specifies the internal
transition from chamber to arm. A **throat** describes narrowing.
Assigning both roles to one support requires evidence for each.
Neither role establishes exterior contact. Preserve the distinction
between a reference window, a provisional throat and a registered
`Mouth`. [Example and interpretation](../docs/content/dfnd/hierarchy_and_paths.md#where-a-chamber-meets-an-arm)

The public [axial throat measurement](../docs/content/user/reading_topography.md#where-does-a-straight-passage-narrow)
uses a registered strict DFND parent ID. The result identifies the original
feature, mesh and two physical openings. Its inner and outer segments
bound a one-dimensional motif for a stated comparison radius. The reader
can distinguish a blocked chord, competing minima and a resolved
measurement. Three-dimensional chamber support requires independent
extent and incidence evidence before registration.

The [route clearance](../docs/content/user/reading_topography.md#measure-clearance-along-a-route)
is an evaluation on one supplied polyline in the parent's captured frame.
It preserves limiting positions, terminal status and radius bounds. The
[junction reader](../docs/content/user/reading_topography.md#inspect-candidate-junctions)
retains whole-region candidate partitions and groups them by their
terminal arms and internal corridors. A graph alternative has physical
opening and crossing IDs without acquiring a separate feature identity.

The [physical junction evaluation](../docs/content/user/reading_topography.md#do-these-cuts-delimit-a-junction)
checks a supplied center and named triples of cuts on a strict
three-opening Channel. Every accepted extent has direct incidence to
three distinct original arms. Its identity refers to the captured
parent, probe, frame, mesh and evaluation-local parts and portals.
The result preserves the connected groups of the common extent,
alternative extents, optional volume bounds and unavailable or
unresolved cases. These measurements are available on demand through
the parent.

The [physical chamber evaluation](../docs/content/user/reading_topography.md#how-much-of-a-chamber-is-shared-by-several-cuts)
checks named sets of internal windows on a captured strict Channel. An
admitted piece contains the supplied center and has no original opening.
Its portals lead directly to distinct arms, each owning one of the original
openings. All accepted alternatives use one common partition, so the
intersection, union and disputed pieces have the same evaluation-local
support. Independent volume bounds are available on request. These
observations stay on the parent. Registration of a `Chamber` uses the
separate qualified containment path.

The [channel motif query](../docs/content/user/reading_topography.md#find-junctions-and-side-arms)
infers physical supports from a strict Channel on demand. A junction, its
connector and a side arm keep their evidence and evaluation-local roles
on the parent. Supported cuts, competing extents and unresolved cases
remain visible. Registering a new topographic feature requires a separate
identity and a validated spatial relation.

The [spatial support query](topography_spatial_support.md) identifies the
captured probe-center region of a strict DFND feature and the free patch
support of its Mouths. Certified axial chambers carry individual
references in their parent's context even when they share underlying
wet-region contributions.

The [physical section query](../docs/content/user/reading_topography.md#does-a-physical-section-separate-the-passage)
returns the clipped connected pieces on the parent, the planar patches
joining those pieces and the surviving groups after blocking the patch
at the station. A clipped wet region may supply separately measured
fractions to more than one piece. These query-local pieces retain the
parent result, original openings and fractional volumes. A spatial
support that independently meets a feature family's invariants can
receive a registered identity and relation after catalogue review.

The [joint partition](DFND/joint_physical_partition.md) can describe
the center of a chamber or a connector between two junctions after
blocking several planar patches. The result records the parent, the
selected original patches, surviving components and their separating
fragments. Its identity is scoped to the captured result and the supplied
cut. A zero-mouth piece can arise from virtual closure of a connected
channel. For promotion, retain evidence establishing a spatial feature
under the original probe conditions and the direction of its relation to
the parent, with the schema and admission checks in the
[implementation route](topography_implementation_route.md#4-interface-and-evaluation-adoption).

## 5. Molecular participants and geometric banks

For [strict DFND contacts](DFND/strict_contact_contract.md), retain
carrier support, region membership, physical reach and limiting atom
contact as separate evidence. Geometric shores and dry depths remain
available under `topography.dfnd` with the positive-area policy. A
change of bank grouping alone cannot promote a topographic feature,
select molecular participants or certify a wall.

A participant refers to an input snapshot and a resolved MolSysMT selection.
Retain the selection expression, syntax, selected atom identities/order, and
mapping. A participant may be a whole molecule, chain, domain, small molecule,
or a user-defined region. Receptor and ligand are contextual roles; neither is
a universal participant type. The general vocabulary does not use `binder`;
AlphaSpace2 may retain it at its provider boundary and in compatibility calls.

Separate biological membership from geometric incidence:

- A tightly contacting dimer can form one DFND dry bank.
- One molecular participant can contribute to several geometric banks/regions.
- One bank can contain contributions from several molecular participants.
- A delimiting atom can support several features or banks simultaneously.

Preserve overlapping geometric membership and its roles. An explicit
largest-bank-wins assignment is a derived partition for a consumer that needs
one; retain the shared-membership evidence. Overlapping user selections must
also declare how counts or unions are evaluated.

Record the participant-definition policy. Geometric dry-contact counts and
molecular-participant counts remain distinct quantities. A fallback from bank
labels to molecule/chain labels cannot silently change the meaning of a count
or the criterion attached to `is_interface`.

### Explicit dry relief

A selected group can support a regional `Protrusion` on dry carriers
within a strict DFND capture. The [bounded dry relief assessment](DFND/relief_and_interface_admission.md#dry-relief-evidence)
measures the connected volume outside the retained center hull in a
supplied direction and stores the clipped dry tetrahedra. A 2D
catalogue feature can thus have a 3D spatial support. Competing
subset hypotheses live on the whole-group record. Their overlap
and uncovered remainder govern whether they qualify as a fixed
partition. The bank remains the structural graph component and can
share shores with wet neighbors outside the relief carriers.
The directional search proposes and assesses groups on this capture.
The report carries source indices, per-group qualifications and
measured overlaps. Registration gives a selected group its feature ID.
The extent comparison measures overlap in stored coordinates across
axes or already aligned captures. It preserves the two captured
support identities and quantitative volume differences.
For two directional searches on one capture, positive volume
intersections connect candidate groups across the views.
An unqualified candidate retains its assessment and a measured
candidate without a link retains its measured support.

## 6. Relations and spatial interfaces

Relations carry a kind, typed endpoints, analysis/characterization context,
definition, evidence, and provenance. Participant and feature identifiers occupy
distinct namespaces. Their endpoint arity and direction are part of the kind.

Certified axial registration is the first public containment path. Each
`Chamber` has one `part_of` relation directed to its captured `Channel` and
an individual clipped support. A terminal relation retains the original exterior
Mouth, its opening and the positive-area interior portal. An interior room
has two oriented portals and zero exterior incidences. Consecutive rooms
record opposite sides of one physical portal. Both endpoints of each
containment share a source occurrence, frame, subdivision and probe query.
The [registration contract](DFND/registered_axial_chambers.md) defines
admission and registry lifecycle for this scope.

The wider relation design also covers `bounded_by`/`mouth_of`, adjacency,
overlap, and derivation. The chamber scope establishes a concrete `part_of`
representation for one pair of endpoint types.
Containment is acyclic; geometric adjacency can be symmetric; a measurement's
target-to-participant direction is explicit. Cross-result correspondence belongs
to a comparison/collection context. Do not apply containment rules to every edge.

The existing child/parent links remain a compatibility view for their supported
boundary and point relationships. They do not already support 2D subregions or
arbitrary relations. General containment must therefore not be implemented by
passing a chamber feature to the existing dimension-restricted connector.

An **interface association** identifies two or more participants and its
criterion. An **interface realization** localizes the associated geometry:
participant-facing patches, a separating wet region when present, contact
boundaries, or another supported realization. Several realizations can belong
to one association. Whole-component multi-participant lining is useful evidence,
but is not sufficient to assert a crisp localized interface patch.

Participant registration alone does not establish an interface. Distinguish a
user-declared association from an inferred association with criterion-satisfying
evidence; neither establishes a localized realization by itself. Bank-based and
molecular criteria retain separate definitions, thresholds and outcomes.

Keep two compatible catalog uses:

- Interface status is an orthogonal descriptor of a Pocket, Void, Channel, or
  other feature. The primary geometric classification remains intact.
- A mixed Interface feature may assemble localized supports when native
  promotion and public invariants are established. It is not created merely
  because two endpoint selections exist.

Explicitly represent unlocalized associations and unavailable measurements.
Neither two facing banks nor a tight molecular contact guarantees a bounded
wet region. Buried interfaces need no mouth; bare interfaces need no promoted
cavity. Do not invent region volume for a contact-only realization.

The [projected interface admission](DFND/relief_and_interface_admission.md)
applies this contract to explicit declarations and two convex planar
footprints. Its positive-area realization has a registered feature ID
and local dry support in the plane perpendicular to the supplied normal.
An `InterfaceRealization` directs the registered feature to its
participant association with the admitted patch as evidence.
The participant footprint can be a convex envelope or the union of
explicitly supplied convex subfootprints. The association is shared
by its qualified realizations. A union retains its footprint parts
and the dry-section coverage of those parts.
Planar topology derives from the union of the projected parts.
Closed and segment-connected components use their own incidence
criteria. Bounded holes describe the projected complement.
The individual holes keep the oriented walks that enclose them,
the islands they contain and their exact squared areas.
Mesh-support atoms outside the declarations retain their geometric
roles.

Wet/dry wall contacts, molecular A–B contacts, and wet/wet constrictions are
different relations. Preserve DFND's shore/beach distinction and solid septum
versus empty-space constriction. The native interface thresholds and molecular
contact thresholds are named policies, not universally interchangeable rules.

## 7. Contextual contact and occupancy evaluations

The [current DFND reader](DFND/resident_pose_evaluation.md) measures
contacts on a strict wet parent or certified axial chamber. Parent
occupancy uses whole carriers. Its denominator may overlap that of
another wet feature. Pass `allow_shared_carriers=False` to decline
that calculation. Chamber occupancy clips the two integrals by the
recorded half-spaces and always requires unshared parent carriers.
A prepared evaluator freezes its original occurrence, wall, relation
and optional reference bounds. Reuse requires the same reference.
The [buried sites](DFND/resident_pose_evaluation.md#what-the-tube-measures)
show why wall agreement alone cannot establish equal denominators.
[Wall chemistry and connected pieces](DFND/feature_wall_areas.md#reference-state-chemistry)
describe the reference wall independently of the supplied pose.

The [pose reach query](DFND/pose_reach_mixed.md#public-reach-query)
attributes a single pose to a selection of wet parents. Its reference
is the union of unexpanded pose balls in the captured frame. Preserve
the portions outside the reporting domain and overlapping the reference.
For the remaining space report the union of hits, misses and a single
uncertainty budget across exact covering sets. The fraction reached
can differ from the fraction of a resident feature filled by that pose.
Overlapping probe bodies imply neither a connection between their
parent components nor passage of the entire pose.

Separate the geometry query from characterization of its result:

```text
geometry(A, query) -> reference feature F
characterize(F, participant B, definition, pose) -> evaluation
geometry(A union B, query) -> assembly features G
```

F and G need not have equal support, identity, or classification. A comparison
can relate them with evidence. Moving B changes a reference evaluation; it
changes the geometry substrate when B is included in the assembly input.

A completed evaluation for pose B0 remains valid for that recorded pose. Moving
to B1 prevents reuse as a current-pose result and requires a new evaluation or
an explicit not-computed state; it does not rewrite historical values or inputs.

An evaluation records target feature/support, participant(s), referenced input
frames and coordinate alignment, definition/version, algorithm, parameters,
units, value state, uncertainty/maturity, and provenance. Separate original
provider results from independent reproductions. A coordinate transform is
recorded; it must not overwrite the input snapshot. Unsupported periodic or
multi-frame conventions require a declared capability or explicit rejection.

The following quantities are distinct:

| Quantity | Required meaning |
| --- | --- |
| Atomic/site contact | A stated distance/radius or other contact predicate on declared supports. |
| Contacted-site weighted volume | Sum of site weights/volumes whose contact predicate is satisfied. |
| Geometric occupied volume | Intersection of a declared reference region with a declared participant volume model. |
| Occupied fraction | A stated numerator divided by a stated reference measure. |
| Buried/contact surface area | A stated surface model and decomposition, not a distance-based proxy. |

For geometric volume, a possible definition is
`vol(reference_region intersect union(participant_vdw_balls))`; both the region
and the volume model must be justified. Multiple participants use an explicit
union or attributed overlap decomposition. Summing individual volumes can
double-count shared occupied space.

AlphaSpace2 `occupiedSpace` sums alpha-site volumes marked by binder contact;
its occupancy divides that sum by pocket space. Reproducing that definition is
valid provider parity, not a geometric-intersection calculation. DFND's
`occupancy_grid` represents sampled empty solvent space after atom exclusion;
it is not the same occupancy quantity. An accessible-volume upper bound must
not silently become an exact occupancy denominator.

States distinguish a computed zero, unavailable capability, not computed,
undefined quantity (including a zero denominator), and failed calculation.
Normalized undefined values do not become zero; retain the untouched provider
representation as evidence. A normalized fraction declares its scale and
domain; percentages and fractions are not interchangeable without conversion.

Evaluations can target validated subregions, not only whole components. A large
connected concavity may contain several functional sites. Chamber/site promotion
must establish support and stability before generic public evaluation uses it.
Legacy scalar attributes remain compatibility projections only when their
definition and selected evaluation are unambiguous.

## 8. Provider admission, capability, and provenance

A capability declaration identifies the available operation, its support kind,
definition/model, supported inputs, and maturity. Declared availability is
separate from result value state and from evidence that a particular backend is
currently installed/reachable. Missing capability is not an empty feature set.

| Source | Public contribution | Admission obligation |
| --- | --- | --- |
| DFND | Grounded regions/boundaries, classification evidence, context and native support. | Preserve query, support, margins, and promotion provenance. |
| fpocket | Reported pockets, alpha spheres, atom mappings and descriptors. | Preserve sphere selection and provider-specific scores/surface definitions. |
| Pocketeer | Reported clustered sites and per-sphere descriptors. | Preserve filtering/order and the exact descriptor support. |
| AlphaSpace2 | Alpha/beta sites, reported pockets, contact-weighted evaluations. | Declare site-volume/contact semantics and additional participant input. |
| CASTp/CASTpFold | Reported regions and surface/mouth aggregates. | Preserve surface model and aggregate multiplicity; one row is not necessarily one Mouth. |
| pyCASTA | Reported region membership and descriptors. | Preserve atom/tetrahedron index roles and original representative-point/score definitions. |

These are semantic obligations, not claims of complete current provider parity.
Provider labels may remain reported-only; inferred classifications are separate
derivations. Do not fabricate a transit graph, individual mouths, exact region,
or canonical geometric measure when exported evidence is insufficient.

`ProviderRun` and `ExternalMeasurement` are existing building blocks. General
native and independently calculated evaluations need equally explicit
definition and provenance; do not force them into an `external_only` record.
Preserve original input/output artifacts, source identities, versions,
parameters, units, maps, checksums, and derivations. Backend execution and method
ownership remain separate axes under the existing third-party ADR.

Physical public quantities use PyUnitWizard. Engine magnitudes require explicit
unit/index-space conversion. Compare measurements only after support, probe,
radii/surface model, definition, algorithm accuracy, and inputs are compatible.
Scientific parity, adapter field preservation, and native DFND validation have
separate gates. Optional runtimes remain lazy DepDigest/SMonitor boundaries.

## 9. Ownership, invalidation, and registry integrity

Analysis data derives from identified input snapshots. A later mutation of a
live MolSysMT object cannot silently retarget a completed result. Concrete
snapshot/revision storage and serialization are implementation-gate decisions.
Canonical records are immutable or changed through validated registry operations;
raw output, derived views, and render caches cannot compete as sources of truth.

| Change | Required effect |
| --- | --- |
| Input coordinates, geometry atom population, radii or mesh policy | New geometry context and affected results. |
| DFND probe/transit/numerical query | New result context; reusable mesh where permitted. |
| Reporting filter or display label | No change to geometric support/source identity. |
| Catalog threshold/policy | New classification derivation; retain geometry provenance. |
| Participant grouping or contact/occupancy definition | New relation/evaluation context; do not rebuild unchanged reference geometry. |
| Partner pose | New reference evaluation; new substrate if the partner is part of geometry input. |

Atomic registration, replacement, rename, removal and copy cover all owned
indexes and references. Reject incompatible or dangling endpoints. A rename
updates addressable references without rewriting source artifacts. Removal
must have a declared reject/cascade policy. A detached copy must not refer back
to the original registry. Extending registries must preserve today's atomic
operations instead of attaching unvalidated parallel dictionaries.

## 10. Acceptance scenarios and ecosystem boundaries

| Scenario | Required interpretation |
| --- | --- |
| Tight A–B dimer, one dry bank | Two molecular participants remain distinguishable; a bank-only interface criterion cannot imply absence of a molecular interface. |
| Buried interface void | Interface characterization does not require a Mouth. |
| Bare contact without bounded wet space | Keep association/patch evidence; no invented cavity or cavity volume. |
| Three participants and shared lining atoms | Preserve arity and overlapping roles; declare union/count attribution. |
| Large concavity with a localized chamber/site | Evaluate the validated subregion; do not assume the entire component is one site. |
| Same lining atoms, different tetrahedral support | Different exact support remains distinguishable. |
| Feature changes catalog name across probe/frames | Preserve context and correspondence evidence; display names are not tracks. |
| Reference receptor versus occupied assembly | Distinct geometry contexts, with explicit comparison if available. |
| AlphaSpace2 partial/zero contact and zero denominator | Preserve its formula, zero versus undefined states, and original versus independent calculation. |
| CASTp row aggregates multiple openings | Preserve multiplicity; no fabricated single-mouth realization. |
| Unsupported support/capability, moved partner, copy/rename/remove | Explicit availability/invalidation and coherent owned references. |

MolSysMT owns topology, selections, molecular coordinates, generic molecular
contacts and surface observables. TopoMT owns topographical supports,
classification, feature-specific relations/evaluations, and engine conversion.
Array-only computational geometry can remain in TopoMT/shared geometry helpers.

Surface chemistry is an orthogonal annotation fed by molecular chemistry; it
does not change a feature's topology. DockingMT can consume regions/evaluations
for pose generation or docking interpretation; PharmacophoreMT can consume
geometry/chemical annotation for its own models. This decision does not move
those packages' responsibilities into Topography or require viewer work.

# Implementation plan for wet topographic features from DFND to Topography

**20 December 2026 · Static synthetic systems.** Can a researcher
start with a molecular system and a probe, inspect a finding in `Topography`
and tell what occupies that space, how it communicates with the exterior
and which parts of its description are uncertain?

**Current work.** The [public baseline](#1-establish-the-public-baseline)
has completed its 21 profiles for incidence and transfer.
The [contact inventory](#2a-complete-the-contact-inventory) has passed
its structural checks. [Measurements on the selected
support](#2b-measure-the-selected-support) have passed the selected
controls. [Local beach existence](local_beach_existence.md) and
[whole-component reach](feature_shore_reach.md) pass the four passage
profiles. [Covered area](feature_shore_areas.md) passes the two selected
polygons. [Dry volume](feature_dry_sweep.md) passes both selected
tetrahedra and the [past-beach volume](feature_past_beach_volume.md)
passes both complete dry meshes. The [full sweep](swept_volume.md)
distinguishes overlapping bodies from connected centers on the six-atom
gates. [Whole-feature coverage](feature_shore_coverage.md) passes the
four passage controls. [Atom roles](#2d-attribute-the-boundary) pass
the selected controls, including contacts with zero area. The first
[fixed-position controls](probe_access_profile.md) and
[boundary passage controls](boundary_passage.md) pass in step 3.
The [fixed-point tests](point_passage.md) recover lattice bypasses,
the side-arm return and two distinct responses to a closing throat.
Continue with [localizing structures](#4-localize-structures-within-a-component).

The [center volume](feature_center_volume.md), optional
[centroid and free position](feature_centroid.md),
[free area of exterior openings](feature_opening_areas.md),
[wall and atomic contact areas](feature_wall_areas.md) and
[limiting atom contacts](feature_atom_contacts.md) are available
by feature ID on captured `shared_faces` parents. The two wall and contact
queries also accept [registered axial chambers](registered_axial_chambers.md#atom-roles-on-both-sides-of-the-throat).
The [complete axial chain](registered_axial_chambers.md#registering-the-complete-chain)
includes chambers between two internal portals. Their physical
measurements use both boundaries within the original wet parent.
The
[center-volume balance](center_volume_balance.md) covers the entire
selection, including hidden components.
Read the [architecture](#architecture-and-responsibilities) and
[contact rules](#contacts-on-the-common-subdivision) before interpreting
the results. The [implementation sequence](#recommended-order-and-stopping-rules)
gives the work, controls and conditions for each decision.
The [coverage matrix](#coverage-matrix) separates physical agreement,
public delivery and interpretation. Record the [cost of each operation](#cost-and-reuse)
from the first run. The [checkpoint](notebook_laboratory_checkpoint.md#where-to-resume-implementation)
tracks execution. Keep the acceptance criteria here fixed during a run.

This is the public delivery view of [stages 5 and 6](feature_and_motif_development_plan.md#6-review-and-deliver-each-result).
The [stage 6 closeout](stage_6_closeout.md) qualifies the declared static
panel. The [two research counters](notebook_laboratory_checkpoint.md#implementation-progress-for-the-two-plans)
measure the underlying stages and the separate probe studies. Further
public scope needs evidence by family. The [spatial itinerary](spatial_characterization_itinerary.md)
supplies individual experiments. The [registry contract](../topography_conceptual_contract.md)
governs identity, measurements and relations.
The [complete static delivery route](../topography_implementation_route.md#complete-the-static-dfnd-to-topography-flow)
orders the remaining wet work, dry and mixed features, and chemical
and molecular readback.

## How this helps drug design

When two subpockets have similar volumes, what can a researcher learn
from their accessibility and the chemistry of their walls? Use this
question to prioritize the information available from a feature ID.

* **Where is there room?** Report the extent of each subpocket and
  distinguish local fit from access through a specified opening.
* **Which atoms face that space?** Tie [chemical characterization](../pending_proposals/topographic_physicochemistry.md)
  to the stated [atom role](#three-questions-per-atom) and spatial support.
  [Trace matched atoms and connected patches](feature_wall_areas.md#reference-state-chemistry)
  before interpreting totals. The [synthetic polarity study](feature_wall_areas.md#polarity-of-the-groups-facing-a-chamber)
  requires explicit model and weighting choices before public use.
* **What does a particular ligand occupy or contact?** Keep the
  [pose evaluation](../topography_conceptual_contract.md#7-contextual-contact-and-occupancy-evaluations)
  separate from what a spherical probe can reach. [Whole and clipped occupancy](resident_pose_evaluation.md#what-the-tube-measures)
  have analytic controls on one channel and its two axial chambers.
  Keep the reference fixed when comparing poses. Competing extents
  and carriers shared by pockets still need spatial ownership.

Synthetic controls establish the meaning of the measurements. After
that phase, [study #191](../pending_proposals/dfnd_fragment_subpocket_accessibility.md)
will test whether accessibility adds information beyond volume and an
existing detector score when ranking experimentally occupied subpockets.
Report a null result or a loss as well as a gain. An observed fragment
position alone cannot establish its entry route or binding affinity.

## What works today

The [dispatcher](../../topomt/get_topography.py) defaults to `pocketeer`.
DFND's [query defaults](../../topomt/dfnd/config.py) are `local_capacity`
and `face`. For the new geometric panel explicitly select `method='dfnd'`,
`connectivity_policy='shared_faces'` and `dry_adjacency='positive_area'`.
The [review of defaults](#review-of-defaults) is a separate decision.

| Layer | Evidence already available | Missing for delivery |
| --- | --- | --- |
| Space for a probe center | Strict local regions, including disconnected parts of a tetrahedron, patches, seams, finite components and hull openings. [Physical controls](strict_contact_contract.md) test against all atoms. | Bound the claim to verified queries. Preserve ties, split ownership, zero clearance and any unresolved reference. Keep trial contact and swept probe volume distinct from center positions. |
| Registered parent and boundary | The [adapter](../../topomt/dfnd/api.py) gives reported parents contextual keys and links eligible mouths in both directions. The [21 profiles](../../docs/content/benchlab/synthetic/wet_feature_baseline.md#what-the-full-panel-checks) check the transfer. | Check the full supported family matrix under filtering, units, selection and registry mutation. A suppressed result, a diagnostic family and an inaccessible region are three different outcomes. |
| Reading a finding | [Depth and physical openings](feature_depth_and_sections.md) on a strict parent, [distances and first exits](../../tests/test_channel_mouth_profile.py) for channels. Native [component analysis](../../topomt/dfnd/component_analysis.py) also exposes bottom-up, walks and probability models. | Give each supported question a route from the feature ID, with a definition, cost and unavailable cases. A depth in graph crossings needs its mesh and reference. A walk needs its transition law. |
| Measuring a region | [Native measurements](../../topomt/dfnd/data.py) distinguish carrier, bare empty and expanded-ball exclusion. [Local moments](local_moments.md), wall areas and partial carrier volumes have experimental controls. | Return a quantity with units, support, error or convergence status. Count only the selected connected portion when another piece shares a carrier. Keep center volume, probe sweep and surface area separate. |
| Interpreting a shape | [Four native families](feature_catalog.md), provisional one-opening refinements under local capacity, and registered `Mouth` boundaries. | Qualify strict morphology, spatial extent and the evidence for refining or withholding a name. Preserve compatibility labels until a reviewed decision. |
| Inside one component | [Chambers and throats](object_model.md) have parent-level examples. Spatial studies localize passages and compare candidate partitions. | Distinguish a motif on a parent, a route evaluation, a landmark and a separately registered feature. General region-to-region containment needs a [supported relation](../topography_conceptual_contract.md#6-relations-and-spatial-interfaces). |

## Architecture and responsibilities

Keep three complementary descriptions of the same input. The **mesh**
describes which cells touch. The **center network** describes where the
probe center can move. The **swept body** describes what the sphere can
reach from those positions. A dry cell can exclude every center and still
contain part of the sphere. Resolve all three against the same frame,
selected atoms, radii, units and convex hull of the atom centers.

| Layer | Responsibility | Evidence passed to the next operation |
| --- | --- | --- |
| Delaunay structure | Build the mesh and common face subdivision. Retain tetrahedra, faces, edges, vertices and source atoms. | Geometry and oriented incidences. Reuse only while the input and mesh remain compatible. |
| Wet network | For each probe, check clearance against all selected atoms and resolve the connected free regions inside each solid tetrahedron. | Region IDs, crossings, finite components and owned openings. Keep the ocean out of interior paths. |
| Dry network | Keep every full-dimensional cell with no admissible center, including isolated cells. Link them by the chosen structural rule. | Banks, shores, hull exposure and separate depths from shores and hull. Retain support for future relief studies. |
| Physical characterization | Measure a specified region, component or subregion and its boundary. Compute body reach and limiting contacts on request. | Center volume, wall and aperture areas, sweep, atom roles, units and uncertainty on explicit supports. |
| Component analysis | Compare depths, bottom-up trees, radius sweeps, routes, first exits and directed walks. Localize passage and confinement along specified routes. | Reproducible observations with endpoints, scale, assumptions and alternatives. Keep costly analyses optional. |
| Interpretation and registration | DFND proposes a family and supported motifs. The [catalogue](feature_catalog.md) governs promotion. `Topography` registers accepted findings and relations. | Feature IDs, eligible children, spatial support, participants, descriptors, evaluations and provenance. Keep a path back to the [native evidence](object_model.md#where-the-evidence-lives). |

One component can support several findings. A parent need not exhaust its
whole component once a subregion is independently delimited. Keep the source
support and the observed feature extent separately recoverable. A count of
openings cannot supply a branch point, and an open patch need not be a
registered `Mouth`.

## How to read one finding at several levels

Keep the [agreed scopes](taxonomy_architecture_decision.md#passage-and-confinement)
and the [three physical descriptions](strict_contact_contract.md#one-model-three-questions).
The scopes answer different questions about one result. Their order below
starts where a reader enters. A finding can have many supports, motifs and
evaluations. Expose a summary first, with a route back to each observation.

| Reader's question | Scope and information to retain |
| --- | --- |
| What did I find? | The registered **topographic feature**, its ID, family, shape, catalogue dimension, maturity, query, source key and relations to other findings. Show eligible `Mouth` children and the number of physical openings separately. |
| Where is it? | Geometric support of the feature or of a specified part. Declare center positions, volume, wall, opening patch, rim, route or landmark. Retain frame, units, probe, uncertainty and how the support can be recovered. |
| What is inside it? | Localized motifs and their incidence. Chambers, arms and branches can occupy regions. A constriction can occupy a band. A position chosen to represent one of them needs its own evidence. Track unassigned and shared support. |
| What can the probe do? | Evaluations at a stated radius or across several. Identify connected destinations, passage, depth, bypass, local confinement and any change of ownership. For directed walks or probabilities also declare the source, sinks and transition law. |
| What forms its boundary? | Exposed openings, wet and dry neighbors, candidate atoms, limiting contacts, wall contributions and molecular identities on the requested support. Retain the different roles below. |
| How was it obtained? | The finite DFND component, local regions, common free patches, mesh and query. Preserve the path from each reported measurement to its native evidence without requiring the user to manipulate a graph. |

These scopes do not imply a chain of registered parents and children.
For instance a route is an evaluation of a channel, a chamber may remain
a motif, and several mouth children may belong to the same parent.

## Contacts on the common subdivision

Use the [strict contact contract](strict_contact_contract.md#one-common-subdivision).
For each positive-area polygon shared by two solid cells, or by a cell
and the hull, distinguish the structural contact from the accessible
part. A single triangle can face several neighbors. A single polygon
can have several disconnected free patches and a blocked remainder.

| Contact | Decision for this polygon | Consequence |
| --- | --- | --- |
| Wet–wet | Two wet cells share the polygon. | Record geometric neighbors independently of passage. |
| Wet–wet, permeable | A connected free patch on the overlap has a local owner on each side. | Link those two wet nodes. Preserve parallel crossings. |
| Wet–wet, impermeable for a pair | The specified regions share no free patch there. | No direct link for that pair. Other pairs and detours can still connect. |
| Wet–dry | The entire polygon is a `shore`. | The center cannot cross. Test body reach separately for each source region. |
| Dry–dry | Two dry cells share the polygon. | Add a structural link under `positive_area`. |
| Wet–hull, free | The center can reach a free patch on the hull. | Group connected hull patches into physical openings with a finite owner. Record the optional `Mouth` ID separately. |
| Wet–hull, blocked | A portion of the hull admits no center. | Retain the blocked extent. It supplies neither an exit nor proof of confinement. |
| Dry–hull | A dry cell shares a polygon with the hull. | Record structural exposure and seed hull depth at zero. There is no center exit. |

Use **positive shared area** as the primary geometric criterion for
dry adjacency in this plan. Compare it with `face` (the same three
vertices), `edge` (a shared Delaunay edge) and `vertex` (a shared atom).
The latter two support alternative grouping studies. A line or point
alone cannot establish a face crossing. Changing dry grouping must
preserve wet connectivity on a fixed mesh and probe. Keep the separate
[shared-edge study](../pending_proposals/dfnd_shared_component_edges.md)
available for comparing distinct wet components.

## Recover the coast, shore, beach and past-beach

Always state the query policy. For strict evidence distinguish **which
cells touch**, **where the center can go** and **where the body reaches**.
Fix the finite component, probe radius and mesh before measuring anything.
Opposite triangles can have different atom triples and still share a
polygon. Inspect every wet–dry contact, including those on sealed wet
cells. Filtering on the `coast` class would miss them.

| Object | Strict meaning | Current evidence and what to expose |
| --- | --- | --- |
| Wet or dry tetrahedron | Wet when some local region admits the center. A dry tetrahedron admits none. A wet tetrahedron can contain several disconnected regions and excluded space. | Preserve every carrier and its four source atoms. Resolve ownership by local region. Retain isolated full-dimensional dry cells. |
| `sealed`, `coast`, `open` | Respectively zero, one to three, or four original faces with a free patch. Count each face once. A sealed wet cell is possible. A strict dry cell is sealed. | This is a carrier class. Even in an open cell the chosen region may own only some exits. |
| Wet–wet crossing and hull opening | A common free patch connects its owners. A connected free patch on the hull supplies a physical opening. | Retain parallel patches, seams, local owners and the optional public mouth ID. Keep the exterior out of the finite-component traversal. |
| Dry bank and `shore` | Positive-area dry–dry polygons link dry cells. The **whole** common wet–dry polygon is a shore. It blocks center passage. | Native records give polygon and incident regions. Keep both dry depths, one from shores and one from the hull. Adjacency does not establish reach. |
| Local `beach` | The part of the relative interior of a shore swept by the open probe body from one incident wet region. The infimum distance must be strictly less than the probe radius. | [Local reach](local_beach_existence.md) tests existence per region and shore. Equality alone is insufficient. The extent still needs a separate measurement. |
| Component coverage | Intersect the same shore with the sweep from the **whole** specified component. Other carriers can contribute. | [Component reach](feature_shore_reach.md) adds 22 polygons to the 129 reached locally in four queries. It identifies shared patches on 127. Measure the union once. |
| `past-beach` | The part of the sweep inside the dry union. This is a volume on the declared mesh. | Include every dry target, including those without a shore. [Two passages](passage_sweep.md) have 38 such targets among 100 reached cells. Conversely 33 shore-bearing cells receive zero. Bound overlap before summing. |

The [local-capacity records](../../topomt/dfnd/components.py) also use
`coast_faces` for wet–dry face incidences. They label each incidence
`shore` when impermeable or `beach` when permeable. The [historical proxy](metrics_contract.md#23-solvent-volume-estimate)
`beach_pocket` collects adjacent dry cells, vertices and a volume estimate.
Keep those fields for reproducibility. Never read a strict swept area or
volume from these labels. The strict builder returns before those local
enrichments because a carrier can support more than one component.

## Which boundary atoms belong to this finding?

### Three questions per atom

Use the [three observations already planned](strict_contact_contract.md#which-atoms-line-the-component)
and [tested on small systems](limiting_contacts.md) as the starting point
for the reader. The [public reader](feature_atom_contacts.md) gives
explicit selections for each question. The [chamber control](registered_axial_chambers.md#atom-roles-on-both-sides-of-the-throat)
uses positive-area lining on a declared strict support. Wider use of
the unqualified term *lining* remains under review in #180.

| Proposed term | Question for one wet component at one probe radius |
| --- | --- |
| **Support atoms** | Which atoms are vertices of the tetrahedra supporting this component? |
| **Lining atoms** | Which atoms form the wall of the space available to the probe center? Retain the extent and dimension of each contribution on the expanded sphere. |
| **Contactable atoms** | Which atoms can the spherical probe touch in the limit from this component? Locate the contact on the original atom. |

Use *lining atoms* in reader-facing English, with the feature specified
where useful, as in *atoms lining the pocket*. The term is familiar in
[cavity studies](https://pmc.ncbi.nlm.nih.gov/articles/PMC2582456/) and
[pathway analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC3475669/).
State the selection rule for each method. The positive-area criterion
below is a proposal for strict DFND. Preserve earlier uses of *lining*
with their original definitions. Introduce *contactable atoms* in prose
as *atoms the probe can touch*. A measured contact in a supplied pose
belongs to a separate evaluation.

For a component $C$ and probe radius $p$, the common geometric test is
$x\in\overline C$ and $\lVert x-a_i\rVert=R_i+p$. The limiting center $x$
and the [physical contact point](limiting_contacts.md#definition-and-units)
are different locations for the same tangency. If any such point counts
as a boundary contribution, the last two atom sets coincide. Under the
[positive-area proposal](../pending_proposals/dfnd_channel_wall_evidence.md#proposal-after-checking-the-inner-windows-15-december-2026),
the lining selection includes only patches. Contactable atoms also include
those with only a curve or isolated point. Preserve dimension and area so
either interpretation can be recovered from the same evidence.

Carrier membership is independent of this test. Nor does reaching an atom
from $C$ imply entry from the exterior. A probe placed in a void can have
contactable atoms. Candidate lists and contacts in a particular ligand
pose have separate uses below.

### Evidence and compatibility

Preserve [each role](../topography_conceptual_contract.md#3-spatial-support-and-representation)
independently, keyed by input atom, parent, support, probe and frame.
Roles can overlap. A single list or a sequence of nested selections loses
information. Every role needs an availability state.

| Role | What qualifies an atom | Availability or decision |
| --- | --- | --- |
| Carrier or boundary support | A source vertex of the parent carriers or of an opening's supporting faces. Preserve the ownership of each opening. | Native and registered `atom_indices` have a declared source role. A mouth triangle vertex alone does not prove contact with the physical rim. |
| Candidate behind a face | A vertex in adjacent dry support selected by the local beach rule. | Keep `beach_pocket` and the compatibility union `accessible_atom_indices`. These candidates do not exhaust or certify physical contacts. |
| Limiting contact from this component | A sequence of admissible centers in the chosen support can approach tangency to the atom under all-atom exclusion. A limiting center can touch several atoms. | [Read by feature ID](feature_atom_contacts.md) and [check the reference](limiting_contacts.md). Distinguish `excluded`, `isolated` (point), `curve` and `patch` by the highest dimension present. Preserve untested or unresolved separately. Strictly free placements have a gap. |
| Wall with positive area | A two-dimensional contact patch on this support. The limiting center lies on the expanded sphere. The physical contact lies on the original atom. | [Both areas and bounds](feature_wall_areas.md) are available by site and region. Scale the wall by $(R_i/(R_i+p))^2$ per atom. Use `wall_atom_indices` for positive area on a wet parent or a registered axial chamber. |
| Molecular participant or actual contact | Recover source indices, groups and selections. A particular ligand pose, contact rule and distance policy define a separate contact evaluation. | Aggregate chemistry over an explicit role with stated area or count weights. A dry bank does not identify a molecule. Probe contact cannot imply ligand binding. |

Three checks prevent a misleading wall selection.

1. [Separated gates](limiting_contacts.md#results-on-two-benchlab-inputs) at
   1.4 Å give the same six support atoms to both pockets. Their positive
   wall patches belong to PDB atoms 1, 2, 3, 4 and 1, 2, 5, 6 respectively.
   Assign them by spatial ownership. The two parents must remain distinct.
2. The [opposite dry tip](strict_contact_contract.md#which-atoms-line-the-component)
   can supply positive wall area while the center remains on the wet side.
   The [groove](mesh_sections.md#what-would-a-vertex-list-miss) at 2.2 Å
   has 40 wall atoms. The SciPy wet vertex union misses 22 of them,
   accounting for 23.83% of the wall area.
3. A [curve or point](../../tests/test_limiting_contacts.py) can have
   zero area yet still constrain placement. Test a confirmed gap on one
   side of the threshold and positive area on the other. Reconcile the
   whole wall with the sum over disjoint [bands](wall_sections.md).
   Count a shared atom once when reporting an atom inventory.

## Acceptance by family

Use the same explicit strict query for the reference comparison and public
readback. Preserve the local-capacity output as a separate comparator.
For each row independently record **geometry**, **registration**, **measurement**
and **interpretation**. A correct registry can faithfully reproduce a coarse
name. A provisional interpretation must remain visible as such.

| Finding | Starting controls and current result | What the user still needs |
| --- | --- | --- |
| Enclosed `Void` | Closed shell and the tetrahedron after closure give enclosure. A void has zero physical openings and undefined depth to the exterior. | Recover its own volume, wall, lining atoms and spatial extent. Separate several voids, a void with an island and a toroidal passage. Follow the same interior across closure, splitting and loss of fit. |
| One opening | The opened shell and the open-roof groove can both give `Pocket`. `OpenConcavity`, `Groove` and `Cleft` refinements use local-capacity observations with provisional thresholds. | Compare the shell, narrow well, groove and flask at several probe sizes. Report the opening, trapping interval if established, lateral escape, depth and elongation independently. Losing fit differs from surviving without an exit. Test [whole and local shapes](wet_morphology_hierarchy.md) including competing interpretations and unresolved extents. |
| `Channel` | The straight and bent tubes and the Y recover incident mouths. Mouth profiles measure distances and first-exit probabilities. | Return a route for a stated objective and endpoints, its length, clearance, limiting section, alternatives and verified wall intervals. Distinguish a bend, crossing, paired junction, blind arm, bypass and a chamber with windows. Count arms from supported corridors. |
| `Percolating` and passage in other families | The [two lattices](confinement_and_percolation_review.md) each have 49 openings. One registers `Percolating` with no mouth children and the other `Channel` with 49. | Preserve all physical opening IDs. Ask which specified sides communicate, even within one opening. Separately localize exposed, confined and unresolved stretches of a route. Both passage and confinement can hold. |
| `Mouth` and internal boundaries | Registered mouths of eligible parents have support and reciprocal links. A chamber window, a throat and a hull opening can lie apart. | Recover the connected aperture, owner, area and adjacent wall. Test a split face, several openings on one carrier, closure, and two nearby necks. Give an internal boundary a physical role before deciding whether to register it. |
| Several motifs or findings in one parent | The [dumbbell](../../docs/content/benchlab/synthetic/dumbbell/index.md) and [four-window chamber](../../docs/content/benchlab/synthetic/chamber_with_four_windows/index.md) exercise cores, necks and access. The [four-room channel](public_axial_capacity.md#ordered-rooms-at-the-captured-probe) preserves two interior rooms and simultaneous joins on one parent. | Review multi-portal containment before registration. Locate subpockets, throats, funnels and junctions with explicit support. Report overlap, unassigned space, uncertainty and alternative partitions. Separate a capacity core from a depth core and a branch region from its representative point. |

Keep [diagnostic families](../../topomt/dfnd/output_status.py) inspectable
at their native level. For this first delivery, distinguish confirmed,
provisional, unsupported and conflicting evidence in the study record.
Do not add new enum values or public types through this plan.

## Recommended order and stopping rules

These six steps implement the open parts of the research plan. Each
capability can reach the reader as soon as its own checks pass. Keep
[BenchLab](notebook_laboratory_checkpoint.md#where-to-resume-implementation)
as the record of completed experiments. The issue links below refer to
Forgejo. This plan changes no scientific rule, default or public field.
Keep the initial panel, supplementary controls and reserved tests
separate. Freeze each reserved input, independent answer, tolerances
and scoring rule before tuning. Hide the answer from the selector.
Once used to change a rule, a case becomes a regression. Reserve a
fresh case to test the revision.

### 1. Establish the public baseline

**Completed on 16 December 2026.** The [execution record](notebook_laboratory_checkpoint.md#six-molecular-wall-profiles)
separates 15 molecular profiles and six adapter profiles. Independent
morphology remains open on 20 profiles. The loaded registry gives
physical openings. The six wall controls still need BenchLab for
local escape at a specified position. Keep the protocol below for replay.

**First delivery · [#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#194](https://git.uibcdf.org/MolI/topomt/issues/194).** Write the
tests for a public reader and a separate reconciliation step. Start
with the three tetrahedron queries, then the two separated-gate queries.
Can the reader distinguish two owners of the same carrier? Save the
first five profiles, their [costs](#cost-and-reuse) and the first
[coverage matrix](#coverage-matrix) before expanding to the full panel.

The panel has **21 system–probe profiles**. Preserve the
[twelve original observations](../../docs/content/benchlab/synthetic/public_projection_audit.md)
and [their regression](../../tests/test_public_projection_audit.py)
unchanged. Replay them under their recorded policies. Run the new
geometric query separately. Count a profile once across backends and
policies, keeping a distinct result for each run.

| System or paired inputs | Probe radii in Å | Profiles | First question |
| --- | --- | ---: | --- |
| [Regular tetrahedron](../../docs/content/benchlab/synthetic/regular_tetrahedron/index.md) | 1.2, 1.4, 1.7 | 3 | Do four openings, enclosure and loss of fit remain distinguishable? |
| [Separated gates](../../docs/content/benchlab/synthetic/separated_gates/index.md) | 1.0, 1.4 | 2 | Do the openings, volumes and wall atoms follow the correct region after the split? |
| [Closed shell](../../docs/content/benchlab/synthetic/closed_shell/index.md) and [shell with opening](../../docs/content/benchlab/synthetic/shell_with_opening/index.md) | 1.4 each | 2 | Can the reader distinguish a void from a region with exterior access? |
| [Three-arm tube](../../docs/content/benchlab/synthetic/branched_tube_y/index.md) | 1.4, 2.4 | 2 | Which three openings belong to the channel when six other pockets are present or absent? |
| [Straight and displaced windows](../../docs/content/benchlab/synthetic/public_projection_audit.md#window-and-chamber-controls) | 0.9375, 1.328125, 1.40625 each | 6 | Does each opening keep its owner as chambers close? Mark these adapter-only inputs. |
| [Narrow tube and groove](../../docs/content/benchlab/synthetic/public_projection_audit.md#local-walls-and-physical-openings) | Tube 1.2, 1.4 and groove 1.4, 2.2 | 4 | Can the reader recover the evidence for lateral enclosure or escape? |
| [Regular and displaced lattices](../../docs/content/benchlab/synthetic/public_projection_audit.md#depth-and-opening-ownership-across-features) | 0.4 each | 2 | Are all 49 physical openings recoverable with zero or 49 registered mouth children? |

For the first five profiles, freeze the expected **finite components
and physical openings** in the order above. The tetrahedron gives
`(1, 4)`, `(1, 0)` and `(0, 0)`. The gates give `(1, 1)` and `(2, 2)`,
with one opening per component after the split. Check ownership even
when totals match. A count of registered `Mouth` children answers a
different question.

#### First delivery and failure controls

Use the packaged PDBs for these five profiles. Select all atoms in frame
zero with their elemental van der Waals radii. Fix `min_size=0`, one
worker and the explicit geometric policies above. Use the independently
received binary64 values in nm for the exact center-hull reference.
Before comparing results, verify the source digest, atom map, coordinates,
radii and probe against what DFND actually received. A model mismatch
blocks the comparison. Preserve the evidence and identify which input
changed. Agreement on two different models cannot qualify the result.

Save the request in its original unit and the received radius in nm. A session
can convert Å through pm before reaching nm. If even one binary64 step
changes, build a new independent reference for that conversion path
before running DFND. Keep both identities. Compare the observable results
across policies only after each passes against its own model. Never widen
the clearance tolerance to force identical inputs.

For each reference, check the partition of native free witnesses and
hull patches, including which component owns each opening. Check public
region and patch membership, source support and both directions of every
registered mouth link. Exchange the two owners at 1.4 Å in a test copy
without changing totals. Require detection of the error. Also test a
duplicate, a missing link and an empty result. Scope exact agreement to
connectivity and incidence. Volumes, wall chemistry and morphology each
need separate evidence.

#### Save three records before comparing them

Freeze the input digest, source atom map, selection, frame, received
coordinates and radii, hull, probe, units, policies, filters, backend
and software versions. Distinguish ideal coordinates from rounded PDB
coordinates. Keep the tube reader's radius and the surveyed radius as
distinct models. Use the molecular entry point wherever possible. The
six adapter-only profiles can test a registry but cannot qualify the
molecular input path.

1. **Physical reference.** Before inspecting DFND, specify the question,
   support, expected result or bounds, tolerance and reference method.
   Record precisely what the independent validator, analytic argument
   or checked construction resolves. Leave other questions open.
2. **Public observation.** Give the reader only `Topography` and the
   requested operation. Use documented fields, `get_features`,
   `parents_of`, `children_of`, [depth](../../tests/test_feature_depth_profile.py)
   and [mouth profiles](../../tests/test_channel_mouth_profile.py) by
   feature ID where supported. Save missing information, empty results
   and errors as observed. Test that the reader never consults `topo.dfnd`,
   `raw_record`, private adapter data or expected answers. Public methods
   may use their own implementation internally.
3. **Native evidence.** Separately export the finite components, local
   owners, openings, contacts, measurements and reasons for suppressing
   a finding. Record the physical meaning of each value. Whole-carrier
   volume cannot stand in for center volume. Keep an unavailable area
   distinct from a measured zero.

The [original audit](../../devtools/benchlab/public_projection_audit.py)
reads the graph to check transfer. Keep that regression. Join the new
records only after saving them separately. Match each result to its
query, support and incidence. Record zero, one or several matches in
either direction and flag ambiguity. IDs are local to a result. Never
fill a missing public field from native evidence.

Report three verdicts separately. Does DFND agree with the physical
reference? Does the registry preserve the intended native result?
Does the evidence justify the morphological interpretation? Test the
tetrahedron at 1.7 Å, where no center fits. Compare it to the opened
shell at 1.4 Å with and without `min_size=1000`. A filtered registry
can look exactly like absence of fit. The [shell controls](notebook_laboratory_checkpoint.md#two-shells-and-a-reporting-filter)
reproduce this ambiguity. For [#37](https://git.uibcdf.org/MolI/topomt/issues/37)
keep the reporting policy distinct from the physical result key.
Test the inclusive threshold against the number of distinct carrier
tetrahedra. Preserve the mapping of each local region to its carrier.
A reader with only an empty list of features must leave the reason
unknown until there is independent evidence of absence or suppression.

**Deliverable.** Keep a versioned BenchLab record with the input
manifest, the three observations, matches, verdicts and a replay test.
Separate reproducible results from machine-specific costs. Compare a
clean run to the frozen record before replacing any expected outcome.
Changing only a public observation must leave the physical verdict intact.

**Done when** every profile has traceable results, including missing data
and disagreements. At the first scientific discrepancy, preserve the
input, reference and observations. Pause and review them with the
maintainer before changing DFND or promotion rules.
An unavailable measurement can be recorded without blocking the baseline.

Before step 2, specify the question, public operation, required support,
units, uncertainty, unavailable cases and [relation requirements](#5-deliver-each-accepted-result-from-a-feature-id)
for each proposed result under #37 and [#38](https://git.uibcdf.org/MolI/topomt/issues/38).
Write its readback test first. Apply step 5 as each capability passes
its controls, then repeat it across the complete registry.

### 2. Complete the common geometry and measurements

Work in the following order under [#180](https://git.uibcdf.org/MolI/topomt/issues/180)
and [#37](https://git.uibcdf.org/MolI/topomt/issues/37). Add a failing
test for each missing capability before changing code. The
[strict component builder](../../topomt/dfnd/components.py) currently
stops before enrichments that assume one wet owner per tetrahedron.
Implement region-aware measurements behind that boundary. Keep the
independent validator and BenchLab proofs outside the runtime package.

#### 2a. Complete the contact inventory

**Delivered for the 21 profiles on 16 December 2026.** Use the
[two contact readers](strict_contact_contract.md#read-contacts-from-either-side-of-the-adapter)
and [replay the controls](notebook_laboratory_checkpoint.md#common-face-inventory).
The blocked set is implicit. Areas and body reach remain separate work.
The following criteria remain in force for changes to either reader.

Reuse the [common subdivision](../../topomt/dfnd/core/mesh_seams.py),
[wet graph](../../topomt/dfnd/region_graph.py) and
[dry contacts](../../topomt/dfnd/core/dry_contacts.py). Make every row
of the [contact table](#contacts-on-the-common-subdivision) recoverable,
including blocked wet–wet and wet–hull portions. Key each piece by mesh,
incident cells, original faces and polygon. Associate free patch IDs and
regional owners with the query. Keep a blocked remainder on its structural
support until ownership of any derived measurement is established.

**Check** that disjoint pieces reconstruct each original face once.
Cover crossed diagonals, flat rows, line and point contacts, mixed
neighbors, split regions, parallel patches and isolated dry cells.
Verify both dry depths, including an absent source, and wet invariance
under the four dry policies. Extend the [contact controls](../../tests/test_dfnd_contact_controls.py)
and [passage checks](../../tests/test_dfnd_contact_review.py).
Replay the [shared-edge control](../pending_proposals/dfnd_shared_component_edges.md)
on atoms 1 and 2 in the gates. The edge is blocked at both radii.
Recover the detour at 1.00 Å and the separate owners at 1.40 Å.
Add a control in which only a vertex is shared. Neither incidence
establishes transit between wet components.

#### 2b. Measure the selected support

**Selected controls passed, 17 December.** The [feature reader and checks](feature_center_volume.md)
cover center volume and a free position per local region. Both shared
carriers in the six-carbon case reconcile by owner. The tube controls
agree across meshes. The [centroid controls](feature_centroid.md) now pass
on the two gate profiles, both enclosed systems and 40 chamber selections.
The public centroid covers a registered parent. Arbitrary cuts remain
study controls. The [opening area reader](feature_opening_areas.md)
recovers each free hull patch by owner on the two gate profiles and
the regular tetrahedron, including the sealed case. Six archived well,
groove and tube profiles also pass. [Wall and contact areas](feature_wall_areas.md)
now recover the original site contributions on these inputs, including
separate owners in shared carriers. The [two balances](center_volume_balance.md)
pass on the two shell series and the full-precision regular tetrahedron
through loss of access and fit. Use the existing [three curves](../../docs/content/benchlab/synthetic/shell_with_opening/access_volumes.ipynb)
for the fixed shell and its two cuts. The live balance reader covers
the full hull at one probe. The checks below remain regression requirements.

Compute center volume, representative positions, depth, wall and opening
areas per region and parent. Keep units, bounds or convergence status
and source keys. Reconcile [partial carriers](local_moments.md) before
aggregating over a component.

**Check** that disjoint parts recover the whole within declared error.
Count overlapping cuts once. Verify alternate units and that a proposed
probe position is free and belongs to its claimed region. A centroid
alone supplies no such guarantee. Replay the [island and box seams](shape_measurements.md#check-the-union-before-judging-the-centroid)
on their fixed supports. Preserve the blocked centroid and separate
free witness on the island. Test containment in the union of the boxes,
including a negative control with a narrow gap.

**Require both physical balances.** Fix the atom model, hull and spatial
target. Use independent estimates with outward error bounds. A residual
interval excluding zero requires review. An interval containing zero
passes only within the width agreed before the run. A wider interval
containing zero is unresolved.

* [Volume across radii](feature_and_motif_development_plan.md#enclosed-volume-across-probe-radii).
  Classify access in the entire hull before clipping to the target.
  Count each open component once even if several mouths reach it.
  Plot $V_{\rm fit}=V_{\rm ocean}+V_{\rm enclosed}$ as three curves
  against probe radius. Fit and ocean-accessible volume cannot increase.
  Enclosed volume can rise and fall. Recover the opened shell at 1.4 Å,
  enclosure at 3.0 Å and loss of fit at 5.0 Å on the reference model.
* [Moving wall](probe_thermodynamics_and_kinetics.md#wall-area-from-the-change-in-habitable-volume).
  At regular radii $-dV_{\rm fit}/dr=\sum_i A_i(r)$. Compare the loss
  of fit volume over an interval with the independently integrated area
  of exposed **expanded** atom spheres, including across transitions.
  Exclude fixed hull and cut surfaces. Count coincident patches once.
  Start with the ideal 5.3 Å tetrahedron over 0.70–0.90 Å (13.78214 Å²
  at 0.80 Å), then test overlapping spheres and changes of connectivity.

#### 2c. Measure body reach on demand

**Checked on selected controls, 18 December.** [Local beach existence](local_beach_existence.md)
matches the independent study on 280 pairs, including the groove polygon
with two contributing regions. [Component reach](feature_shore_reach.md)
preserves the local decisions, matches the 22 additional polygon IDs and
finds a shared patch on all 127 polygons reached from both groups.

The [area reader](feature_shore_areas.md) bounds local, remote, shared
and combined reach on one selected polygon. The two measured polygons,
analytic sections, split ownership and precision controls pass.
The [aggregate reader](feature_shore_coverage.md) adds disjoint
polygons after combining all local owners. It retains each polygon ID
and both exclusive areas. All 151 reached polygons and 127 shared
patches are identified across the four profiles with selective
refinement. Area widths remain separate from positive reach.

The [dry cell reader](feature_dry_sweep.md) bounds each selected
tetrahedron once. The two passage targets meet the pilot widths.
The controls include a dry cell with no shore and two shores sharing
one target. The local and remote breakdown changes with the shore.

The [past-beach reader](feature_past_beach_volume.md) reuses source
trees and verifies the solid partition before summing the dry targets.
The [passage controls](passage_sweep.md) match for all 1,106 cells,
including 38 reached cells without a shore and 33 excluded cells with
a shore. Both totals meet the study width. The tests separate budget
exhaustion on the sum from undecided contributions.

The [full sweep reader](swept_volume.md) bounds the union inside the
captured hull, preserving distinct owners, shared and exclusive parts,
wet and dry subtotals and the selected center volume. The gates below
pass on both graph backends. The dry subtotal agrees with the past-beach
reader on the mixed ring at matching depth. Whole-hull bounds intersect
across the three square bipyramid tilings. These tests establish the
listed decisions on small controls. Widths on larger hulls remain open.

**Route-local reach, 21 December.** The [slab controls](slab_probe_body_results.md)
restrict the source to one connected center piece and retain the original
dry targets. The proved placements extend beyond virtual caps and include
contactable atoms outside the selected tetrahedral support. The sum of
disjoint certified dry subsets gives a lower bound. The
[complete clipped-source sweep](slab_past_beach_results.md) bounds the
union across both original dry partitions. It proves positive reach in
three cells without a shore and reports the remaining uncertainty in the
total volume.

**Handoff.** The [threshold controls](shore_reach_bounds.md) and
[remote coverage](component_shore_reach.md) support proceeding to
[atom roles](#2d-attribute-the-boundary). Neither a positive planar
coverage nor a swept volume identifies a particular atom in contact.
Keep the area and sweep precision limits above visible in later studies.

**Can the probe reach the same space from disconnected components?**
Extend the [within-component union](swept_union.md#which-union) to
distinct finite components.
For their [body sweeps](strict_contact_contract.md#body-reach-and-contact)
$S_1,S_2$ on the same target, bound the exclusive parts, overlap and
union. Require $|S_1\cup S_2|=|S_1|+|S_2|-|S_1\cap S_2|$ within the
declared error. Preserve both owners of a shared part. For more components,
measure the union directly or account for all multiplicities. Overlap
alone establishes neither a center path nor containment.

Use the [six-atom gates](../../topomt/data/systems/synthetic/separated_gates.pdb)
as an analytic test in Å. These predictions use exact decimal inputs
with $R=1.70$. Recheck the inequalities on the received model before
comparison. Only 1.00 and 1.40 Å belong to the 21 profiles.

* At 1.00 Å recover the connected passage. At 1.40 Å the centers
  $(\pm1.35,0,1.98)$ lie inside tetrahedron B (atoms 1, 2, 3, 5).
  Their minimum squared atom distance is $9.7429>3.10^2$.
  Throughout the hull $|y|,|z|\le 2$. The squared distance to the
  nearer of atoms 1 and 2 is $x^2+(2-|y|)^2+z^2\le x^2+8$, so no center
  can cross $x=0$. Yet the midpoint lies strictly inside both probe
  balls and B. This proves positive shared volume **inside a wet
  carrier**, outside past-beach.
* At 1.60 Å the centers $(\pm4,0,1.5)$ still fit. Every free center
  satisfies $x^2>3.30^2-8=1.70^2$. The opposite sweeps are disjoint.
* At the limiting radius $p=(8-R^2)/(2R)=511/340$ Å the same
  bound gives $|x|>p$, excluding shared volume. Below that threshold
  while $R+p\ge\sqrt{8}$, choose $\sqrt{(R+p)^2-8}<d<p$. Centers
  $(\pm d,0,z)$ just below $z=2$ lie inside B, clear the four distant
  atoms and have overlapping bodies. Keep this exact boundary test
  separate from rounded probes.

#### 2d. Attribute the boundary

**Checked on selected controls, 18 December.** The [atom contact reader](feature_atom_contacts.md)
recovers both gate pockets, the opposite dry vertex and the quarter
circle, including the two threshold crossings. It preserves the wall
balance, agrees across three bipyramid meshes and recovers 40 wall
atoms on the groove at 2.2 Å. The original study covered one registered
parent and its local regions. The [26 December study](../../docs/content/benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md)
adds six measured chambers in three tube controls and checks the
contact ranks and area bounds against each independent box.
Retain the criteria below for future
subregions and for the end-to-end review.

Recover support, limiting contact dimension, wall area and physical
contact location per atom and spatial support. Preserve existing atom
lists. Keep public names and the lining criterion under review.

**Check** the [three atom controls](#evidence-and-compatibility),
including the opposite dry vertex. Recover each pocket's own wall by
component and repeat the check from its feature ID in step 5. Reconcile
the sum of disjoint atom patches with the moving wall in step 2b before
converting areas to the original atom surfaces.

**For all four steps**, report an unresolved result when a search or
measurement exhausts its budget before reaching the requested precision.
Preserve the bound obtained and its units. Separate three sources of
variation in every comparison.

* **Numerical accuracy.** Compare backends on the same mesh, input and
  policy. Check both graphs, incidence and bounds before changing meshes.
* **Tessellation.** Replay the three [square bipyramid meshes](strict_contact_contract.md#what-survives-retriangulation).
  Recover two components and two openings as dry cell counts change
  from two to one to zero. Compare physical quantities on identical
  spatial targets. Dry bank count, hop depth and past-beach volume
  depend on the tessellation.
* **Atomic model.** Replay [bounded radii](feature_and_motif_development_plan.md#access-under-bounded-atomic-radii)
  on the ideal tetrahedron with $R_i=1.70\pm0.02$ Å. Require escape
  at 1.30 Å, model-dependent access at 1.35 Å and enclosure at 1.40 Å.
  Record both witnesses for model dependence separately from numerical
  uncertainty.

**Done for a measurement** when the positive and negative controls,
relevant balances, ownership and uncertainty checks pass on its
declared support. Keep unresolved targets outside the qualified scope.

### 3. Distinguish opening, passage and confinement

Under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) and
[#180](https://git.uibcdf.org/MolI/topomt/issues/180), follow the
[passage hierarchy](taxonomy_architecture_decision.md#passage-and-confinement).
**In progress.** [Fixed-position access](probe_access_profile.md)
separates trapping, loss of fit and unresolved evidence at the selected
positions in the opened shell, well, groove and flask controls.
The thin tube links midpoint enclosure to one of four surviving voids.
The [matched collar study](../../docs/content/benchlab/synthetic/matched_well_collar/index.md)
separates a change in mouth closure from a change in fit. It returns
opening areas and checked enclosed volumes by public feature ID and
shows that an excluded anchor can coexist with a nearby trapped
region on reprobe.

The [open-depression volume study](../../docs/content/benchlab/synthetic/surface_groove/open_volume_ancestry.md)
follows the whole original feature in the groove and the shallow well.
It traces the later openings by boundary witness under a common
denominator for the center volumes. Retain those controls when
combining escape evidence with the spatial shape of a depression.

The [boundary passage study](boundary_passage.md) connects public
parents to chosen ends in the thin tube, complete lattice and separated
gates. Passage and local confinement coexist in the thin tube even
when two side exits remain open outside the covered band.

The [point passage study](point_passage.md) tests the same endpoints
across all 16 lattice cuts. All four lanes together are necessary to
block passage. Only the two-gate side arm bypasses a blockage of the
direct path. These are graph interventions with independent geometric
controls. Under a physical change of probe size, the
[toroidal void](toroidal_circuit.md#fixed-points-across-the-transition)
retains passage between the fixed points after losing a winding
path. The [asymmetric dumbbell](point_passage.md#changing-the-physical-probe)
keeps both points habitable and separates them into distinct voids.
The selected passage cases are now checked. Carry this distinction
into localization before developing a general morphology rule.

The [registered section exit panel](public_section_exits_protocol.md)
qualifies sampled exits from the tube, groove, lattices, four-arm
crossing and offset window through the parent feature ID. The public
query preserves physical openings and separates them from the two
selected terminal portions. It reports an unresolved result where the
four rays have no owned exit. The
[connected section and slab panel](connected_section_access_results.md)
checks the selected piece more fully within a bounded window, with
separate original hull and virtual cap incidence. The
[slab boundary panel](slab_boundary_results.md) measures the curved
wall and structural shores of that selected piece. The
[route profile panel](route_access_profile_results.md) verifies these
measurements on explicit intervals, including nested windows whose
conclusions differ with scale. Automatic interval and scale selection,
body reach on those shores and any future catalogue decision keep their
independent acceptance checks.

**Done when** the evidence identifies the supported intervals, bypasses,
ambiguities and counterexamples. Freeze each proposed classification
rule before evaluating unseen geometries. Keep weak evidence as descriptors
and review any change to a public name with the maintainer.

### 4. Localize structures within a component

Under [#179](https://git.uibcdf.org/MolI/topomt/issues/179), preserve
graph predictions from mouth distances, bottom-up trees, first exits
and uphill and downhill walks. Compare them with measured sections,
radius-dependent accessibility and connected corridors using the
[spatial itinerary](spatial_characterization_itinerary.md). Keep the
shared-plane Y as a regression, including the [failed localization
tests](spatial_characterization_itinerary.md#5-locate-and-review-motifs).
Retain the original 2.5 Å point and 4 Å witness tolerances. Agreement
about arm incidence alone cannot validate a fork's position.

* Reserve a displaced unequal-arm fork and matched bend before tuning.
  Withhold their locations and arm directions. Contrast a blind arm
  with a rejoining arm and a four-arm crossing with two nearby forks.
  Distinguish a chamber served by windows from a branching passage.
* Recover [two capacity cores and one depth core](feature_and_motif_development_plan.md#read-cores-and-saddles-on-the-parent-feature)
  on the five-node tube. Locate the depth core at the throat. Repeat
  the comparison on physical supports before assigning either motif.
* For a [saddle between surface depressions](feature_and_motif_development_plan.md#depth-merge-tree-at-a-fixed-radius),
  require continuity along the designated wall. Include a shorter
  connection through the interior that misses the surface pass.

Save the graph prediction before adding coordinates, then radius
dependence and, if useful, walk statistics. For each addition report
which ambiguous assignments it resolves, which regressions it causes
and how much it costs on the same candidates.

The [reserved transfer](unequal_arm_junction.md) passes three-arm
incidence and the point and witness tolerances. Spatial reconstruction
recovers the reference volume and includes more of the arms. The
terminal-triple selector abstains on the paired bend. Keep this
result as an acceptance control when evaluating new section rules.

The [paired junction study](paired_junction_corridor.md) verifies
section incidences against the power-cell reference. The detour
width and thinning order affect the volume assigned to the
connector even when the terminal labels agree. Record corridor
coverage separately from pooled junction error.

The [physical core comparison](tube_core_fields.md) recovers the
two capacity branches and the throat depth peak on two meshes
of identical free space. The hop count and depth plateau volume
depend on the mesh. Report their geometric support separately
when assessing a chamber or throat. The [surface saddle control](surface_pass.md)
separates two tied routes along the wall from a shorter interior
bypass at the same depth join. The [wall-height sweep](surface_wall_sweep.md)
automatically recovers two tied first passes and a single lower
pass after a row displacement. The [detached banks](interior_wall_join.md)
have the same graph-depth join and a certified absence of wall
passage under the declared layer bound. The [raised-wall transfer](raised_wall_pass.md)
localizes and checks a positive pass with noncoplanar centers.
The [overhang transfer](overhang_pass.md) follows nonmonotone
apertures on a supplied separator and separates slice closure
from full-volume connectivity. The [displaced separator](displaced_separator.md)
recovers the held-out offset within a declared orientation and
abstains on the detached banks. The [oblique separator](oblique_separator.md)
recovers orientation and offset from vertical planes proposed by
native wall atoms. The
[off-center witnesses](oblique_separator.md#transfer-to-off-center-basin-witnesses)
recover the same wall with two different opposing pairs, and the
same-basin pair yields no separator. The
[paired overhangs](oblique_separator.md#two-equally-ranked-physical-walls)
retain both equally supported planes. Independent checks
distinguish three regions in the closed slice from connected
volume below it. The
[staggered openings](oblique_separator.md#staggered-openings-and-a-path-that-changes-height)
separate the two local passages from end-to-end sectional passage
and bind a route that changes height to the DFN. The search now
recovers both local walls in the registered window by recording
the exactly coincident upper-limit contacts separately.
The [inclined overhangs](oblique_separator.md#supplied-planes-that-lean-with-height)
check weighted sweeps on supplied nonvertical planes. The test
retains the distinction between a gap and a passage by locating
the gap witness in the full section. The
[restricted plane search](oblique_separator.md#infer-the-lean-and-offset-in-a-prescribed-direction)
recovers an unknown lean and offset from positive-area wall
atoms when the horizontal direction is supplied. The
[joint plane search](oblique_separator.md#infer-yaw-and-lean-together)
recovers both angles and the offset on mixed walls with two
fixed transverse sides. The [changing footprint](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/switching_footprint.md)
checks a transfer between two sides of a box at a rational corner event.
More general hulls and separating supports remain open.

The [registered layer passage query](public_layer_passage.md) transfers
the tested section and cap decisions to a feature ID. Its named separators
preserve one-sided gaps and parallel alternatives as evaluations.
[The wall-event query](public_wall_events.md) attaches height and
position brackets and the limiting atoms to each supplied wall support.
The sampled basin incidence and cap result retain their own scope.
The [inference query](public_wall_separator_inference.md) now
proposes the wall from positive-area lining atoms. It preserves
ambiguous alternatives and binds motifs to the limiting atoms of
both the event and the newly connected gap on a resolved wall.

The [motif extent audit](../../docs/content/benchlab/synthetic/two_chamber_tube/motif_extent_audit.md)
quantifies agreement and disagreement about assignment on the paired tube
and junction controls. Correct opening incidence alone leaves a disputed
extent around the junctions and connector.

The [inferred chamber cut](../../docs/content/benchlab/synthetic/two_chamber_tube/inferred_chambers.md)
uses the detected throat to measure both rooms on the matched meshes.
Retain the split carrier's volume per side and the known terminal
incidence when testing any transfer to a curved corridor.

The [axial capacity query](public_axial_capacity.md) qualifies both
peak locations and the throat limit on the same two meshes.
It retains the sampled component supporting each core and the
passing and failing native support on either side of the throat
radius. Use this result with the chamber cut when reviewing
which extents have the evidence required for a relation. On the
[two-chamber readback](axial_chamber_motifs.md), both parts at the
captured probe have independently checked volumes, terminal mouths
and one shared interior portal. The parent query returns their
connected extents and shared carrier fractions as motifs.

**Done when** the study scores location, missed and excess volume,
incident openings and false branches separately. Retain shared and
unassigned regions. Record alternative partitions where the evidence
cannot distinguish a chamber, throat, subpocket, fork or bypass.

### 5. Deliver each accepted result from a feature ID

Follow [#37](https://git.uibcdf.org/MolI/topomt/issues/37),
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) and the
[component analysis API](../pending_proposals/dfn_component_analysis_api.md).
Review each result against the [relation contract](../topography_conceptual_contract.md#6-relations-and-spatial-interfaces).

| Evidence | What to deliver | Condition for separate registration |
| --- | --- | --- |
| A measurement or answer to a query | Descriptor on its owner, or evaluation with objective and inputs, such as a route between mouths | A new value or alternate route alone creates no new feature. |
| Localized core, throat band or junction region | Motif with extent, method and uncertainty on the parent | A proposed landmark or internal boundary needs a reproducible point or boundary, its own meaning and a supported relation. Preserve the extent. |
| Exterior opening | Physical aperture with owner and support | Register a `Mouth` only for an eligible parent under the catalogue rules. Verify both directions of the link. |
| Delimited chamber or subpocket | Motif until independently supported as a region | Require its own extent, identity, validated family and acyclic `part_of` relation. The current boundary and point links cannot represent a nested 2D catalogue feature. |

The first shipped scope is a [bounded axial throat](motif_extent_delivery.md#parent-id-measurement).
It returns the extent on a checked chord between exactly two physical
openings and gives a reason when that chord cannot yield a resolved motif.
The [follow-up](motif_extent_delivery.md#refined-bend-spatial-junctions-and-public-queries)
adds clearance on an explicit polyline and competing graph junctions
for parents with three or four physical openings. The reserved
qualification panel tests both operations at their declared scopes.
The [physical section reader](physical_section_partition.md) adds
connected halfspace pieces, opening incidence and fractional volume
bounds after blocking one selected planar patch.

The [public junction evaluator](public_junction_evaluation.md) uses a
supplied center and named cut triples on a strict three-mouth
`Channel`. It reports original mouth incidence, admitted and rejected
alternatives, common and possible support, and optional volume bounds.
The [channel motif query](public_channel_motifs.md) infers the proposals
from the parent and extends checked readback to the static crossing,
linked forks and straight-corridor side arms. The measured pieces
and their alternative boundaries are available as motifs on the parent.

The [axial registration guard](registered_axial_chambers.md) exercises the
first nested feature scope. One certified separating portal and two connected
extents with distinct original mouths qualify two `Chamber` features and
their `part_of` relations. Selection of a general chamber boundary remains
a scientific qualification question for nonaxial and multiply connected
parents.

The [rectangular controls](registered_axial_chambers.md#a-single-limiting-radius-can-hide-another-throat)
recover a held-out registered pair, then expose a third room with
zero exterior mouths. That room is measurable between two portals
on the parent. Keep this distinction in readback and in the review
of the proposed extension to several axial throats.

Test the relation endpoints, direction and permitted multiplicity.
Shared atom support and overlapping sweeps do not establish containment
or access. Preserve source atoms, units and provenance. Test filtering,
parent links, rename, removal, copying, stale support and saved results.
Keep unsupported relations in the study record pending schema review.

Before declaring the support contract complete under #37, repeat a
parent and mouth query on a reordered selection. Recover the original
atom map, frame and coordinate convention. Change the live input after
capture and verify that previous findings retain their original support.
Reject cross-system reuse without a correspondence. Check one saved
provider result with incomplete geometry to ensure the reader reports
missing capability accurately. This interoperability check sits outside
the DFND panel and needs no new external execution.

**Done when** a reader can reproduce the answer or a documented
unavailability from a feature ID without traversing the graph. Show a
working example and the cost of optional analysis. Update the catalogue,
[reader's map](../../docs/content/user/feature_hierarchy_doc.md), method
documentation, support contract, attribution and tests together for
each accepted public change.

### 6. Qualify the supported capabilities

Use the [reference panel](https://git.uibcdf.org/MolI/topomt/issues/41)
and extend the baseline with near-threshold, ambiguous, multi-component
and held-out controls. Run Python and Rust on the same strict inputs.
Require matching physical ownership and agreement within prespecified
measurement tolerances. Compare the dry graph on the same mesh.
Verify the built package and executable examples before claiming general
support.

#### Cost and reuse

Start with one worker and bounded library threads. Record hardware,
software versions, backend, worker count, wall time and peak resident
memory including subprocesses. Set time, memory and precision budgets
before each run. Stop safely on resource pressure and retain partial
bounds. Starting with the first profile, distinguish four costs.

1. Basic detection, with separate times for mesh, connectivity,
   registration and public reading.
2. Requested measurements, including volumes, wall atoms and body reach.
3. Optional route searches, radius series and stochastic analyses.
4. Offline reference construction and verification.

Verify that basic detection skips sweep integration and stochastic
analysis. Before adding work to this path, specify the acceptable
overhead using the baseline. Compare repeated cold and warm runs on
the same inputs and machine. Test reuse against fresh computation.
Invalidate incompatible results when the source, selection, frame,
units, mesh, query, support, method version or required precision
changes. A cached bound must meet the requested accuracy.

#### Coverage matrix

The [stage 6 family record](stage_6_family_coverage.md) links the current
bounded controls to the remaining scientific scope of each family.

Track **detection, classification, spatial extent, geometry, boundary
atoms, motifs and relations, public access and independent validation**
for each applicable family in the [family table](#acceptance-by-family).
Keep one observation per profile, finding or expected absence, capability
and query. Link the reference, actual result, test, evidence and owning
issue. Record geometry, registration, measurement and interpretation
separately so a correct transfer can coexist with an unresolved name.

Use `pending`, `pass`, `discrepancy`, `unavailable`, `unresolved` or
`not applicable` with a reason. For instance, the verified absence of
a wet region at 1.7 Å in the tetrahedron passes the detection check.
Wall area for that absent region is inapplicable. A missing area for
the existing void at 1.4 Å is unavailable. Freeze the applicable checks
before the run.

Keep the expected behaviour of each operation distinct from scientific
coverage. A documented refusal to give a depth for an invalid ID can
pass an API test. It supplies no depth measurement. An enclosed parent
with undefined exterior depth can pass the enclosure test. An execution
failure, missing backend or reference that ran out of budget cannot be
counted as a verified absence. Preserve the failed stage and reason.

**Count profiles and systems separately.** In the [frozen audit](../../docs/content/benchlab/synthetic/artifacts/public_projection_audit_v1.json)
the two lattices account for 98 of 112 physical openings and 49 of 63
registered mouths. Counting every opening as an independent success
would give two systems most of the weight.

1. Preserve all finding-level observations. For each family, capability
   and applicable profile, count one check. It passes only if every
   required finding or absence and every required run passes. Look for
   missing, extra, duplicate and wrongly assigned findings. Keep each
   failure visible. Additional backends, policies and filters contribute
   evidence to that check without increasing its weight.
2. Show passing profiles over applicable profiles. Include pending,
   unavailable, unresolved and discrepant checks in the denominator.
   Also report the mean of the within-system fractions, giving each
   eligible system equal weight regardless of its number of probes.
   Define system IDs in advance. Show counts, exclusions and reasons.
   Leave an empty denominator undefined. Version changes of scope.
3. Report public access, physical agreement, robustness and precision
   separately, distinguishing molecular runs from adapter-only tests.
   Include a negative or ambiguous control and an executable public
   example before accepting a capability. A high fraction cannot clear
   a scientific discrepancy. These figures describe coverage of the
   stated panel. They do not estimate general scientific confidence or
   change the two research counters.

#### Review of defaults

The [four-case comparison](stage_6_closeout.md#review-of-query-policies)
supports keeping `shared_faces` and `positive_area` explicit for the
geometric panel. It documents the different wet registration and dry
grouping that a default change could bring. Existing defaults are
`local_capacity` and `face`.

Evaluate `shared_faces` with `positive_area` as the candidate DFND
defaults. First compare `local_capacity` with `shared_faces` at fixed
`face`, then compare `face` with `positive_area` at fixed `shared_faces`.
Keep explicit `edge` and `vertex` controls. Document changes to results,
query identities, saved records, resource costs and migration examples.
Check that existing explicit policies remain reproducible.

Retain today's defaults until the maintainer reviews the acceptance
matrix, compatibility and cost. Changing the top-level engine is an
independent decision. Record the outcome and rationale in the
[method book](../../docs/content/dfnd/index.md), checkpoint and owning
issues before closing the work.

## After static wet geometry

Use the verified wall support for [chemical characterization](../pending_proposals/topographic_physicochemistry.md)
under [#151](https://git.uibcdf.org/MolI/topomt/issues/151). The
[composition reader](feature_wall_areas.md#composition-on-the-measured-wall)
reports the contributing atoms and weights. Keep supplied categories,
hydrophobic site matches and polarity under distinct definitions. A molecular
interface additionally requires identified participants. After the
synthetic phase, compare the geometry with [observed pose contacts](https://git.uibcdf.org/MolI/topomt/issues/39)
and test the [fragment question](#how-this-helps-drug-design).

[Probe kinetics and thermodynamics](probe_thermodynamics_and_kinetics.md)
can enrich a supported feature. Keep equilibrium weights, first exits,
approach through a funnel, physical timing and maximum caliber under
their own acceptance criteria. [Time-dependent tracking](dynamic_topology.md)
is a later study. These extensions can proceed independently of a
validated static reading.
